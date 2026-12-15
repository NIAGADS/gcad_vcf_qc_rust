//! Split runs: QC one chromosome as parallel `--region` jobs, one per varoco companion shard.

mod merge;
mod plan;

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result};

pub use plan::build_plan;
pub(crate) use plan::parse_contig_line;

/// `split-plan`: tile a masked export into one `--region` job per companion shard.
#[derive(clap::Args, Debug)]
pub struct SplitPlanArgs {
    /// Masked varoco export (VCF.gz with ##varoco_exportQC) to split
    #[arg(short, long)]
    pub vcf: PathBuf,

    /// Split only this region (chr:start-end) instead of the whole contig
    #[arg(long)]
    pub region: Option<String>,

    /// Explicit companion qc.parquet file, in shard order; repeat per file (default: discover
    /// them beside the VCF)
    #[arg(long)]
    pub qc_parquet: Vec<PathBuf>,

    /// Write the plan here (default: stdout)
    #[arg(short, long)]
    pub output: Option<PathBuf>,
}

/// `merge`: combine the outputs of the jobs of a plan into the files of a single run.
#[derive(clap::Args, Debug)]
pub struct MergeArgs {
    /// plan.tsv written by split-plan
    #[arg(long)]
    pub plan: PathBuf,

    /// Directory holding one sub-directory per job with that job's outputs
    #[arg(long)]
    pub parts: PathBuf,

    /// Output directory for the merged files
    #[arg(short, long)]
    pub output: PathBuf,
}

/// Runs `split-plan`: writes the plan to `-o` or stdout.
pub fn run_split_plan(args: &SplitPlanArgs) -> Result<()> {
    let plan = build_plan(&args.vcf, args.region.as_deref(), &args.qc_parquet)?;
    log::info!(
        "Plan: {} job(s) tiling {} ({})",
        plan.jobs.len(),
        plan.span_region(),
        if plan.whole_contig { "whole contig" } else { "--region" }
    );
    match &args.output {
        Some(path) => {
            let mut w = BufWriter::new(
                File::create(path).with_context(|| format!("failed to create {}", path.display()))?,
            );
            plan.write(&mut w)?;
            w.flush()?;
            log::info!("Wrote {}", path.display());
        }
        None => plan.write(&mut std::io::stdout().lock())?,
    }
    Ok(())
}

/// Runs `merge`.
pub fn run_merge(args: &MergeArgs) -> Result<()> {
    merge::merge(&args.plan, &args.parts, &args.output).map(|_| ())
}
