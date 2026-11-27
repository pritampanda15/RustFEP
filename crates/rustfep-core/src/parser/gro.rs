//! Fast GROMACS `.gro` (single and multi-frame trajectory) and `.pdb` coordinate parser.
//!
//! Coordinates are always returned in nanometers (nm) to match GROMACS internal conventions.

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomCoord {
    /// 1-based global atom serial index.
    pub index: usize,
    pub resnr: i32,
    pub resname: String,
    pub atom_name: String,
    /// Coordinates in nm.
    pub xyz: [f64; 3],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TrajectoryFrame {
    pub title: String,
    pub atoms: Vec<AtomCoord>,
    /// Box vectors (at least 3 diagonal lengths in nm, if present).
    pub box_nm: [f64; 3],
}

/// Parse one or more concatenated GROMACS `.gro` frames (e.g., from `gmx trjconv -o traj.gro`).
pub fn parse_gro_trajectory(text: &str) -> Result<Vec<TrajectoryFrame>> {
    let lines: Vec<&str> = text.lines().collect();
    let mut frames = Vec::new();
    let mut idx = 0usize;

    while idx + 2 < lines.len() {
        let title = lines[idx].trim().to_string();
        idx += 1;
        let n_atoms: usize = lines[idx].trim().parse().map_err(|_| {
            FepError::Parse(format!(
                "invalid atom count in .gro at line {}: {:?}",
                idx + 1,
                lines[idx]
            ))
        })?;
        idx += 1;
        if idx + n_atoms >= lines.len() {
            return Err(FepError::Parse(format!(
                "truncated .gro frame expecting {n_atoms} atoms"
            )));
        }

        let mut atoms = Vec::with_capacity(n_atoms);
        for a in 0..n_atoms {
            let l = lines[idx + a];
            let atom = parse_gro_atom_line(l, a + 1)?;
            atoms.push(atom);
        }
        idx += n_atoms;

        let box_tokens: Vec<f64> = lines[idx]
            .split_whitespace()
            .filter_map(|t| t.parse::<f64>().ok())
            .collect();
        let box_nm = if box_tokens.len() >= 3 {
            [box_tokens[0], box_tokens[1], box_tokens[2]]
        } else {
            [0.0, 0.0, 0.0]
        };
        idx += 1;

        frames.push(TrajectoryFrame {
            title,
            atoms,
            box_nm,
        });
    }

    if frames.is_empty() {
        return Err(FepError::Parse("no valid .gro frames found".to_string()));
    }
    Ok(frames)
}

fn parse_gro_atom_line(line: &str, serial: usize) -> Result<AtomCoord> {
    // Fixed-width GRO format:
    // %5d%-5s%5s%5d%8.3f%8.3f%8.3f
    if line.len() >= 44 {
        let resnr = line[0..5].trim().parse::<i32>().unwrap_or(1);
        let resname = line[5..10].trim().to_string();
        let atom_name = line[10..15].trim().to_string();
        let x = line[20..28].trim().parse::<f64>();
        let y = line[28..36].trim().parse::<f64>();
        let z = line[36..44].trim().parse::<f64>();
        if let (Ok(x), Ok(y), Ok(z)) = (x, y, z) {
            return Ok(AtomCoord {
                index: serial,
                resnr,
                resname,
                atom_name,
                xyz: [x, y, z],
            });
        }
    }
    // Whitespace fallback for non-standard precision `.gro` files
    let toks: Vec<&str> = line.split_whitespace().collect();
    if toks.len() >= 6 {
        let x: f64 = toks[3].parse().map_err(|_| FepError::Parse(line.to_string()))?;
        let y: f64 = toks[4].parse().map_err(|_| FepError::Parse(line.to_string()))?;
        let z: f64 = toks[5].parse().map_err(|_| FepError::Parse(line.to_string()))?;
        let (resnr, resname) = split_res_token(toks[0]);
        return Ok(AtomCoord {
            index: serial,
            resnr,
            resname,
            atom_name: toks[1].to_string(),
            xyz: [x, y, z],
        });
    }
    Err(FepError::Parse(format!("malformed .gro atom line: {line}")))
}

fn split_res_token(tok: &str) -> (i32, String) {
    let digits = tok.bytes().take_while(|b| b.is_ascii_digit()).count();
    let resnr = tok[..digits].parse::<i32>().unwrap_or(1);
    let resname = tok[digits..].to_string();
    (resnr, resname)
}

/// Parse one or more PDB models (`MODEL`/`ENDMDL`, or single structure) into nm coordinates.
pub fn parse_pdb_trajectory(text: &str) -> Result<Vec<TrajectoryFrame>> {
    let mut frames = Vec::new();
    let mut current: Vec<AtomCoord> = Vec::new();

    for line in text.lines() {
        if line.starts_with("ENDMDL") {
            if !current.is_empty() {
                frames.push(TrajectoryFrame {
                    title: format!("MODEL {}", frames.len() + 1),
                    atoms: std::mem::take(&mut current),
                    box_nm: [0.0, 0.0, 0.0],
                });
            }
            continue;
        }
        if (line.starts_with("ATOM  ") || line.starts_with("HETATM")) && line.len() >= 54 {
            let atom_name = line[12..16].trim().to_string();
            let resname = line[17..20].trim().to_string();
            let resnr = line[22..26].trim().parse::<i32>().unwrap_or(1);
            let x = line[30..38].trim().parse::<f64>().unwrap_or(0.0) * 0.1; // A -> nm
            let y = line[38..46].trim().parse::<f64>().unwrap_or(0.0) * 0.1;
            let z = line[46..54].trim().parse::<f64>().unwrap_or(0.0) * 0.1;
            let index = current.len() + 1;
            current.push(AtomCoord {
                index,
                resnr,
                resname,
                atom_name,
                xyz: [x, y, z],
            });
        }
    }
    if !current.is_empty() {
        frames.push(TrajectoryFrame {
            title: format!("MODEL {}", frames.len() + 1),
            atoms: current,
            box_nm: [0.0, 0.0, 0.0],
        });
    }
    if frames.is_empty() {
        return Err(FepError::Parse("no ATOM/HETATM records found in PDB".to_string()));
    }
    Ok(frames)
}
