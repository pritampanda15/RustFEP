//! Parallel memory-mapped GROMACS `dhdl.xvg` discovery and loader (`memmap2` + `rayon`).

use std::fs::File;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use memmap2::Mmap;
use rayon::prelude::*;
use rustfep_core::parser::xvg::{parse_dhdl_bytes, DhdlWindow};

/// Recursively discover GROMACS `dhdl.xvg` / `md.xvg` files under `root` matching `pattern`.
pub fn discover_xvg_files(root: &Path, filename_filter: Option<&str>) -> Result<Vec<PathBuf>> {
    if root.is_file() {
        return Ok(vec![root.to_path_buf()]);
    }
    let mut found = Vec::new();
    collect_xvg_recursive(root, filename_filter, &mut found)?;
    if found.is_empty() {
        bail!(
            "no matching .xvg files found under {} (filter={:?})",
            root.display(),
            filename_filter
        );
    }
    found.sort();
    Ok(found)
}

fn collect_xvg_recursive(
    dir: &Path,
    filename_filter: Option<&str>,
    out: &mut Vec<PathBuf>,
) -> Result<()> {
    for entry in std::fs::read_dir(dir)
        .with_context(|| format!("failed to read directory {}", dir.display()))?
    {
        let entry = entry?;
        let path = entry.path();
        if path.is_dir() {
            collect_xvg_recursive(&path, filename_filter, out)?;
        } else if path.extension().and_then(|e| e.to_str()) == Some("xvg") {
            let fname = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
            let matches = match filename_filter {
                Some(f) => fname == f || fname.contains(f),
                None => {
                    // Default: prefer dhdl*.xvg or md.xvg (skip eq.xvg / npt.xvg if md.xvg exists)
                    fname.contains("dhdl") || fname == "md.xvg"
                }
            };
            if matches {
                out.push(path);
            }
        }
    }
    Ok(())
}

/// Parse a slice of `.xvg` paths in parallel using zero-copy `memmap2` + `rayon`.
pub fn load_xvg_parallel(paths: &[PathBuf]) -> Result<Vec<DhdlWindow>> {
    let parsed: Vec<Result<DhdlWindow>> = paths
        .par_iter()
        .map(|p| {
            let file = File::open(p).with_context(|| format!("open {}", p.display()))?;
            let meta = file.metadata()?;
            if meta.len() == 0 {
                bail!("{}: empty file", p.display());
            }
            // SAFETY: file is opened read-only for duration of parse_dhdl_bytes.
            let mmap = unsafe { Mmap::map(&file) }
                .with_context(|| format!("mmap {}", p.display()))?;
            let win = parse_dhdl_bytes(&mmap, p.display().to_string())
                .with_context(|| format!("parse {}", p.display()))?;
            Ok(win)
        })
        .collect();

    let mut windows = Vec::with_capacity(parsed.len());
    for item in parsed {
        windows.push(item?);
    }
    if windows.iter().all(|w| w.state_index.is_some()) {
        windows.sort_by_key(|w| w.state_index.unwrap());
    }
    Ok(windows)
}
