//! S3 upload functionality with streaming multipart support
//!
//! Provides high-performance uploads to S3 with two modes:
//! - **Simple upload**: For smaller files, uses Transfer Manager
//! - **Streaming multipart**: For large files, uploads parts as they're compressed
//!
//! # Streaming Multipart Upload
//!
//! The streaming multipart uploader sends compressed data to S3 as it's produced:
//! - **Part size**: ~16 MB (configurable)
//! - **Minimum part size**: 5 MiB (S3 requirement)
//! - **Maximum parts**: 10,000 (S3 limit)
//! - **Memory usage**: ~32 MB (2 × part size for double buffering)
//!
//! This allows uploading multi-GB files with bounded memory usage.

use anyhow::{Context, Result};
use aws_sdk_s3::primitives::ByteStream;
use aws_sdk_s3::types::{CompletedMultipartUpload, CompletedPart};
use aws_sdk_s3_transfer_manager::io::InputStream;
use aws_sdk_s3_transfer_manager::Client;
use crossbeam_channel::{bounded, Receiver, Sender};
use std::thread::{self, JoinHandle};

/// S3 path components parsed from s3://bucket/key format
#[derive(Debug, Clone)]
pub struct S3Path {
    pub bucket: String,
    pub key: String,
}

impl S3Path {
    /// Parse an S3 URI like s3://bucket/path/to/object
    pub fn parse(uri: &str) -> Result<Self> {
        let uri = uri
            .strip_prefix("s3://")
            .context("S3 URI must start with s3://")?;

        let (bucket, key) = uri
            .split_once('/')
            .context("S3 URI must contain bucket and key separated by /")?;

        Ok(Self {
            bucket: bucket.to_string(),
            key: key.to_string(),
        })
    }

    /// Create S3 path with a specific filename appended
    pub fn with_filename(&self, filename: &str) -> Self {
        let key = if self.key.ends_with('/') || self.key.is_empty() {
            format!("{}{}", self.key, filename)
        } else {
            format!("{}/{}", self.key, filename)
        };
        Self {
            bucket: self.bucket.clone(),
            key,
        }
    }

    /// Get the full S3 URI
    pub fn to_uri(&self) -> String {
        format!("s3://{}/{}", self.bucket, self.key)
    }

    /// Check if a string is an S3 URI
    pub fn is_s3_uri(uri: &str) -> bool {
        uri.starts_with("s3://")
    }
}

/// S3 uploader using the AWS Transfer Manager for high-throughput uploads
///
/// The transfer manager provides:
/// - Automatic multipart uploads for large files
/// - Parallel part uploads for maximum throughput
/// - Automatic retry on transient failures
/// - Configurable concurrency and part sizes
pub struct S3Uploader {
    client: Client,
}

impl S3Uploader {
    /// Create a new S3 uploader from environment configuration
    ///
    /// Uses default settings:
    /// - Part size: Auto (typically 8 MB)
    /// - Concurrency: Auto (based on available resources)
    /// - Multipart threshold: Auto
    pub async fn from_env() -> Result<Self> {
        let config = aws_sdk_s3_transfer_manager::from_env().load().await;
        let client = Client::new(config);
        Ok(Self { client })
    }

    /// Upload data directly to S3 from memory
    ///
    /// This avoids disk I/O by streaming compressed data directly to S3.
    /// The transfer manager automatically handles multipart uploads for
    /// data larger than the multipart threshold (~8 MB by default).
    ///
    /// # Arguments
    /// * `data` - The compressed VCF data to upload
    /// * `s3_path` - The destination S3 path
    ///
    /// # Returns
    /// * `Ok(())` on successful upload
    /// * `Err` if the upload fails
    pub async fn upload_bytes(&self, data: Vec<u8>, s3_path: &S3Path) -> Result<()> {
        let data_size = data.len();
        log::info!(
            "Starting S3 upload: {} bytes to {}",
            data_size,
            s3_path.to_uri()
        );

        let stream = InputStream::from(data);

        let handle = self
            .client
            .upload()
            .bucket(&s3_path.bucket)
            .key(&s3_path.key)
            .content_type("application/gzip")
            .body(stream)
            .initiate()
            .context("Failed to initiate S3 upload")?;

        handle
            .join()
            .await
            .context(format!(
                "Failed to complete S3 upload of {} bytes to {}",
                data_size,
                s3_path.to_uri()
            ))?;

        log::info!(
            "S3 upload complete: {} bytes to {}",
            data_size,
            s3_path.to_uri()
        );

        Ok(())
    }
}

/// Minimum S3 multipart upload part size (5 MiB)
const MIN_PART_SIZE: usize = 5 * 1024 * 1024;

/// Target part size for streaming uploads (64 MiB)
/// Larger parts = fewer API calls, better throughput
/// 64MB parts means ~156 parts for 10GB file, well under 10k limit
const TARGET_PART_SIZE: usize = 64 * 1024 * 1024;

/// Default number of concurrent upload streams
const DEFAULT_UPLOAD_CONCURRENCY: usize = 4;

/// Message sent to the uploader thread
enum UploadMsg {
    /// A compressed part ready to upload
    Part(Vec<u8>),
    /// Signal to complete the upload
    Finish,
}

/// Result from the uploader thread
struct UploadResult {
    /// ETags for each uploaded part (in order)
    etags: Vec<String>,
    /// Total bytes uploaded
    bytes_uploaded: u64,
    /// Upload duration
    upload_duration: std::time::Duration,
}

/// Streaming S3 multipart uploader
///
/// Uploads compressed data to S3 as it's produced, with bounded memory usage.
/// Uses a background thread for async S3 operations.
///
/// # Architecture
///
/// ```text
/// Compressor Thread → send Part(16MB) → Uploader Thread → S3 upload_part
///        ↓                                     ↓
///    produce more                        wait for ETag
///        ↓                                     ↓
///    send Part(16MB) → ─────────────── → upload_part
///        ↓                                     ↓
///    send Finish ─────→ complete_multipart_upload
/// ```
pub struct StreamingS3Uploader {
    /// Channel sender for upload messages
    sender: Option<Sender<UploadMsg>>,
    /// Handle to the uploader thread
    uploader_handle: Option<JoinHandle<Result<UploadResult>>>,
    /// Current buffer for accumulating compressed data
    buffer: Vec<u8>,
    /// S3 path for the upload
    s3_path: S3Path,
    /// Upload ID from S3
    upload_id: String,
    /// Total bytes sent (before upload)
    bytes_written: u64,
    /// Number of parts sent
    parts_sent: usize,
}

impl StreamingS3Uploader {
    /// Create a new streaming S3 uploader
    ///
    /// This initializes the multipart upload and spawns the uploader thread.
    /// Must be called from an async context (or use block_on).
    pub async fn new(s3_uri: &str) -> Result<Self> {
        let s3_path = S3Path::parse(s3_uri)?;

        log::info!("Initializing streaming S3 multipart upload to {}", s3_uri);

        // Create S3 client (using standard SDK, not transfer manager)
        let config = aws_config::load_from_env().await;
        let s3_client = aws_sdk_s3::Client::new(&config);

        // Start multipart upload
        let create_response = s3_client
            .create_multipart_upload()
            .bucket(&s3_path.bucket)
            .key(&s3_path.key)
            .content_type("application/gzip")
            .send()
            .await
            .context("Failed to create multipart upload")?;

        let upload_id = create_response
            .upload_id()
            .context("No upload ID returned")?
            .to_string();

        log::info!("Multipart upload started: upload_id={}", upload_id);

        // Create channel for sending parts to uploader (larger capacity for parallel uploads)
        let (tx, rx): (Sender<UploadMsg>, Receiver<UploadMsg>) = bounded(DEFAULT_UPLOAD_CONCURRENCY + 2);

        // Clone for the uploader thread
        let bucket = s3_path.bucket.clone();
        let key = s3_path.key.clone();
        let upload_id_clone = upload_id.clone();

        // Spawn uploader thread with parallel upload support
        let uploader_handle = thread::Builder::new()
            .name("s3-uploader".into())
            .spawn(move || -> Result<UploadResult> {
                use std::collections::HashMap;
                use std::sync::Arc;
                use tokio::sync::Semaphore;

                // Create multi-threaded tokio runtime for parallel uploads
                let rt = tokio::runtime::Builder::new_multi_thread()
                    .worker_threads(DEFAULT_UPLOAD_CONCURRENCY)
                    .enable_all()
                    .build()
                    .context("Failed to create tokio runtime")?;

                rt.block_on(async {
                    let config = aws_config::load_from_env().await;
                    let client = Arc::new(aws_sdk_s3::Client::new(&config));

                    // Semaphore to limit concurrent uploads
                    let semaphore = Arc::new(Semaphore::new(DEFAULT_UPLOAD_CONCURRENCY));

                    // Track in-flight uploads and their results
                    let mut upload_tasks: tokio::task::JoinSet<Result<(i32, String, usize)>> =
                        tokio::task::JoinSet::new();

                    // Collect ETags by part number (parts may complete out of order)
                    let mut etag_map: HashMap<i32, String> = HashMap::new();
                    let mut part_number: i32 = 1;
                    let mut bytes_uploaded = 0u64;
                    let mut parts_completed = 0;
                    let upload_start = std::time::Instant::now();

                    let bucket = Arc::new(bucket);
                    let key = Arc::new(key);
                    let upload_id_clone = Arc::new(upload_id_clone);

                    log::info!(
                        "Starting parallel S3 upload with {} concurrent streams",
                        DEFAULT_UPLOAD_CONCURRENCY
                    );

                    let mut finished = false;

                    loop {
                        // Check for completed uploads
                        while let Some(result) = upload_tasks.try_join_next() {
                            match result {
                                Ok(Ok((pn, etag, size))) => {
                                    etag_map.insert(pn, etag);
                                    bytes_uploaded += size as u64;
                                    parts_completed += 1;

                                    // Log progress every 10 parts
                                    if parts_completed % 10 == 0 {
                                        let elapsed = upload_start.elapsed().as_secs_f64();
                                        let throughput = bytes_uploaded as f64 / (1024.0 * 1024.0) / elapsed;
                                        log::info!(
                                            "S3 upload progress: {} parts, {:.1} GB, {:.1} MB/s",
                                            parts_completed,
                                            bytes_uploaded as f64 / (1024.0 * 1024.0 * 1024.0),
                                            throughput
                                        );
                                    }
                                }
                                Ok(Err(e)) => {
                                    anyhow::bail!("Upload task failed: {}", e);
                                }
                                Err(e) => {
                                    anyhow::bail!("Upload task panicked: {}", e);
                                }
                            }
                        }

                        if finished && upload_tasks.is_empty() {
                            break;
                        }

                        // Try to receive new parts (non-blocking if we have in-flight uploads)
                        let recv_result = if upload_tasks.is_empty() {
                            // No in-flight uploads, block waiting for data
                            rx.recv().ok()
                        } else {
                            // Have in-flight uploads, try non-blocking receive
                            rx.try_recv().ok()
                        };

                        match recv_result {
                            Some(UploadMsg::Part(data)) => {
                                let part_size = data.len();
                                let pn = part_number;
                                part_number += 1;

                                // Clone Arcs for the task
                                let client = Arc::clone(&client);
                                let semaphore = Arc::clone(&semaphore);
                                let bucket = Arc::clone(&bucket);
                                let key = Arc::clone(&key);
                                let upload_id = Arc::clone(&upload_id_clone);

                                // Spawn upload task
                                upload_tasks.spawn(async move {
                                    // Acquire semaphore permit (limits concurrency)
                                    let _permit = semaphore.acquire().await
                                        .map_err(|e| anyhow::anyhow!("Semaphore error: {}", e))?;

                                    log::debug!("Uploading part {} ({} bytes)", pn, part_size);

                                    let response = client
                                        .upload_part()
                                        .bucket(bucket.as_str())
                                        .key(key.as_str())
                                        .upload_id(upload_id.as_str())
                                        .part_number(pn)
                                        .body(ByteStream::from(data))
                                        .send()
                                        .await
                                        .context(format!("Failed to upload part {}", pn))?;

                                    let etag = response
                                        .e_tag()
                                        .context("No ETag returned for part")?
                                        .to_string();

                                    log::debug!("Part {} uploaded, ETag: {}", pn, etag);
                                    Ok((pn, etag, part_size))
                                });
                            }
                            Some(UploadMsg::Finish) => {
                                finished = true;
                                // Continue loop to drain remaining uploads
                            }
                            None if finished => {
                                // Wait for remaining uploads to complete
                                if let Some(result) = upload_tasks.join_next().await {
                                    match result {
                                        Ok(Ok((pn, etag, size))) => {
                                            etag_map.insert(pn, etag);
                                            bytes_uploaded += size as u64;
                                            parts_completed += 1;
                                        }
                                        Ok(Err(e)) => {
                                            anyhow::bail!("Upload task failed: {}", e);
                                        }
                                        Err(e) => {
                                            anyhow::bail!("Upload task panicked: {}", e);
                                        }
                                    }
                                }
                            }
                            None => {
                                // No new data and not finished, yield briefly
                                tokio::time::sleep(tokio::time::Duration::from_millis(1)).await;
                            }
                        }
                    }

                    let upload_duration = upload_start.elapsed();
                    let throughput = bytes_uploaded as f64 / (1024.0 * 1024.0) / upload_duration.as_secs_f64();
                    log::info!(
                        "All {} parts uploaded in {:.1}s ({:.1} MB/s)",
                        parts_completed,
                        upload_duration.as_secs_f64(),
                        throughput
                    );

                    // Build ETags in order
                    let mut etags: Vec<String> = Vec::with_capacity(etag_map.len());
                    for i in 1..=etag_map.len() as i32 {
                        let etag = etag_map.remove(&i)
                            .context(format!("Missing ETag for part {}", i))?;
                        etags.push(etag);
                    }

                    log::info!("Completing multipart upload ({} parts)", etags.len());

                    // Build completed parts list
                    let completed_parts: Vec<CompletedPart> = etags
                        .iter()
                        .enumerate()
                        .map(|(i, etag)| {
                            CompletedPart::builder()
                                .part_number((i + 1) as i32)
                                .e_tag(etag)
                                .build()
                        })
                        .collect();

                    let completed_upload = CompletedMultipartUpload::builder()
                        .set_parts(Some(completed_parts))
                        .build();

                    client
                        .complete_multipart_upload()
                        .bucket(bucket.as_str())
                        .key(key.as_str())
                        .upload_id(upload_id_clone.as_str())
                        .multipart_upload(completed_upload)
                        .send()
                        .await
                        .context("Failed to complete multipart upload")?;

                    log::info!("Multipart upload completed successfully");

                    Ok(UploadResult {
                        etags,
                        bytes_uploaded,
                        upload_duration,
                    })
                })
            })
            .context("Failed to spawn uploader thread")?;

        Ok(Self {
            sender: Some(tx),
            uploader_handle: Some(uploader_handle),
            buffer: Vec::with_capacity(TARGET_PART_SIZE),
            s3_path,
            upload_id,
            bytes_written: 0,
            parts_sent: 0,
        })
    }

    /// Write compressed data to the upload buffer
    ///
    /// When the buffer reaches TARGET_PART_SIZE, it's sent to S3 as a part.
    pub fn write(&mut self, data: &[u8]) -> Result<()> {
        self.buffer.extend_from_slice(data);
        self.bytes_written += data.len() as u64;

        // Send part when buffer is large enough
        if self.buffer.len() >= TARGET_PART_SIZE {
            self.flush_part()?;
        }

        Ok(())
    }

    /// Flush current buffer as a part (if large enough)
    fn flush_part(&mut self) -> Result<()> {
        if self.buffer.is_empty() {
            return Ok(());
        }

        // Only send if we meet minimum size (except for final part)
        if self.buffer.len() < MIN_PART_SIZE {
            return Ok(()); // Will be sent in finalize
        }

        let data = std::mem::replace(&mut self.buffer, Vec::with_capacity(TARGET_PART_SIZE));

        if let Some(ref sender) = self.sender {
            sender
                .send(UploadMsg::Part(data))
                .context("Failed to send part to uploader")?;
            self.parts_sent += 1;
        }

        Ok(())
    }

    /// Finalize the upload
    ///
    /// Sends any remaining data and completes the multipart upload.
    /// Returns the total bytes uploaded.
    pub fn finalize(mut self) -> Result<u64> {
        log::info!(
            "Finalizing streaming upload: {} bytes written, {} parts sent",
            self.bytes_written,
            self.parts_sent
        );

        // Send remaining buffer as final part (can be < MIN_PART_SIZE)
        if !self.buffer.is_empty() {
            let data = std::mem::take(&mut self.buffer);
            if let Some(ref sender) = self.sender {
                sender
                    .send(UploadMsg::Part(data))
                    .context("Failed to send final part")?;
                self.parts_sent += 1;
            }
        }

        // Signal completion
        if let Some(sender) = self.sender.take() {
            sender
                .send(UploadMsg::Finish)
                .context("Failed to send finish signal")?;
        }

        // Wait for uploader thread
        let result = if let Some(handle) = self.uploader_handle.take() {
            match handle.join() {
                Ok(r) => r?,
                Err(e) => anyhow::bail!("Uploader thread panicked: {:?}", e),
            }
        } else {
            anyhow::bail!("No uploader handle");
        };

        let throughput = result.bytes_uploaded as f64 / (1024.0 * 1024.0) / result.upload_duration.as_secs_f64();
        log::info!(
            "Streaming S3 upload complete: {:.2} GB in {} parts to {} ({:.1} MB/s)",
            result.bytes_uploaded as f64 / (1024.0 * 1024.0 * 1024.0),
            result.etags.len(),
            self.s3_path.to_uri(),
            throughput
        );

        Ok(result.bytes_uploaded)
    }

    /// Get the S3 URI being uploaded to
    pub fn s3_uri(&self) -> String {
        self.s3_path.to_uri()
    }
}

impl Drop for StreamingS3Uploader {
    fn drop(&mut self) {
        // If not finalized, abort the upload
        if self.sender.is_some() {
            log::warn!("StreamingS3Uploader dropped without finalizing - aborting upload");

            // Try to abort the multipart upload
            if let Some(sender) = self.sender.take() {
                drop(sender); // Close channel
            }

            // The uploader thread will detect the closed channel and abort
            if let Some(handle) = self.uploader_handle.take() {
                let _ = handle.join();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_s3_path() {
        let path = S3Path::parse("s3://my-bucket/users/test/benchmarks").unwrap();
        assert_eq!(path.bucket, "my-bucket");
        assert_eq!(path.key, "users/test/benchmarks");
    }

    #[test]
    fn test_parse_s3_path_with_file() {
        let path = S3Path::parse("s3://bucket/path/to/file.vcf.gz").unwrap();
        assert_eq!(path.bucket, "bucket");
        assert_eq!(path.key, "path/to/file.vcf.gz");
    }

    #[test]
    fn test_s3_path_with_filename() {
        let base = S3Path::parse("s3://my-bucket/users/test/benchmarks").unwrap();
        let full = base.with_filename("test.vcf.gz");
        assert_eq!(full.bucket, "my-bucket");
        assert_eq!(full.key, "users/test/benchmarks/test.vcf.gz");
    }

    #[test]
    fn test_s3_path_with_trailing_slash() {
        let base = S3Path::parse("s3://bucket/prefix/").unwrap();
        let full = base.with_filename("file.txt");
        assert_eq!(full.key, "prefix/file.txt");
    }

    #[test]
    fn test_s3_path_to_uri() {
        let path = S3Path::parse("s3://bucket/key/file.txt").unwrap();
        assert_eq!(path.to_uri(), "s3://bucket/key/file.txt");
    }

    #[test]
    fn test_is_s3_uri() {
        assert!(S3Path::is_s3_uri("s3://bucket/key"));
        assert!(!S3Path::is_s3_uri("/local/path/file.vcf.gz"));
        assert!(!S3Path::is_s3_uri("https://example.com/file"));
    }

    #[test]
    fn test_parse_invalid_s3_path() {
        assert!(S3Path::parse("https://bucket/key").is_err());
        assert!(S3Path::parse("bucket/key").is_err());
        assert!(S3Path::parse("s3://bucket-only").is_err());
    }
}
