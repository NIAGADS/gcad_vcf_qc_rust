/*
 * C bridge for savvy SAV2 reader
 * Header file for Rust FFI
 */

#ifndef SAV_BRIDGE_H
#define SAV_BRIDGE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// Opaque handle type
typedef struct SavReaderHandle SavReaderHandle;

// Reader lifecycle
SavReaderHandle* sav_reader_new(const char* file_path);
void sav_reader_free(SavReaderHandle* handle);
int sav_reader_good(const SavReaderHandle* handle);
const char* sav_reader_error(const SavReaderHandle* handle);

// Sample access
size_t sav_reader_sample_count(const SavReaderHandle* handle);
const char* sav_reader_sample_name(const SavReaderHandle* handle, size_t idx);
size_t sav_reader_subset_samples(SavReaderHandle* handle, const char** sample_ids, size_t count);

// File header lines (key/value pairs)
size_t sav_reader_header_count(const SavReaderHandle* handle);
const char* sav_reader_header_key(const SavReaderHandle* handle, size_t idx);
const char* sav_reader_header_value(const SavReaderHandle* handle, size_t idx);

// Region queries
int sav_reader_set_region(SavReaderHandle* handle, const char* chrom, uint64_t start, uint64_t end);

// Reading variants
int sav_reader_read(SavReaderHandle* handle);

// Variant site info
const char* sav_variant_chrom(const SavReaderHandle* handle);
uint32_t sav_variant_pos(const SavReaderHandle* handle);
const char* sav_variant_id(const SavReaderHandle* handle);
const char* sav_variant_ref(const SavReaderHandle* handle);
size_t sav_variant_alt_count(const SavReaderHandle* handle);
const char* sav_variant_alt(const SavReaderHandle* handle, size_t idx);
float sav_variant_qual(const SavReaderHandle* handle);

// Filters
size_t sav_variant_filter_count(const SavReaderHandle* handle);
const char* sav_variant_filter(const SavReaderHandle* handle, size_t idx);

// FORMAT fields
int sav_variant_has_format(const SavReaderHandle* handle, const char* key);
size_t sav_variant_get_gt(const SavReaderHandle* handle, int8_t* gt_data, size_t max_size);
int sav_variant_get_dp(const SavReaderHandle* handle, int32_t* dp_data, size_t max_size);
int sav_variant_get_gq(const SavReaderHandle* handle, int32_t* gq_data, size_t max_size);
size_t sav_variant_get_ad(const SavReaderHandle* handle, int32_t* ad_data, size_t max_size);

// INFO fields
int sav_variant_get_info_string(const SavReaderHandle* handle, const char* key, char* buf, size_t buf_size);
int sav_variant_get_info_int(const SavReaderHandle* handle, const char* key, int32_t* value);
int sav_variant_get_info_float(const SavReaderHandle* handle, const char* key, float* value);

#ifdef __cplusplus
}
#endif

#endif // SAV_BRIDGE_H
