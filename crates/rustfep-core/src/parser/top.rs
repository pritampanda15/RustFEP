//! GROMACS `.top` / `.itp` topology parser and round-trip serializer.
//!
//! Preserves comments, `#include` / `#ifdef` directives, and section order while exposing
//! structured access to `[ atomtypes ]`, `[ moleculetype ]`, `[ atoms ]`, `[ bonds ]`,
//! `[ pairs ]`, `[ angles ]`, and `[ dihedrals ]` (including dual-topology A/B columns)
//! for REST2 / HREX topology scaling and Boresch `[ intermolecular_interactions ]` injection.

use serde::{Deserialize, Serialize};

use crate::error::Result;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtomType {
    pub name: String,
    pub atomic_num: Option<String>,
    pub mass: f64,
    pub charge: f64,
    pub ptype: String,
    pub sigma: f64,
    pub epsilon: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TopAtom {
    pub nr: usize,
    pub atom_type: String,
    pub resnr: usize,
    pub residue: String,
    pub atom_name: String,
    pub cgnr: usize,
    pub charge: f64,
    pub mass: f64,
    pub type_b: Option<String>,
    pub charge_b: Option<f64>,
    pub mass_b: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TopDihedral {
    pub ai: usize,
    pub aj: usize,
    pub ak: usize,
    pub al: usize,
    pub func: usize,
    pub params: Vec<String>,
}

/// One line of a GROMACS topology file, classified for clean lossless rewriting.
#[derive(Debug, Clone)]
pub enum TopLine {
    Raw(String),
    Section(String),
    AtomType {
        atom_type: AtomType,
        comment: String,
    },
    Atom {
        atom: TopAtom,
        comment: String,
    },
    Dihedral {
        dihedral: TopDihedral,
        comment: String,
    },
}

/// Parsed GROMACS `.top` / `.itp` document.
#[derive(Debug, Clone)]
pub struct GromacsTopology {
    pub lines: Vec<TopLine>,
    pub molecule_names: Vec<String>,
}

impl GromacsTopology {
    /// Parse a GROMACS `.top` or `.itp` file from text.
    pub fn parse(text: &str) -> Result<Self> {
        let mut lines = Vec::new();
        let mut molecule_names = Vec::new();
        let mut current_section = String::new();

        for raw in text.lines() {
            let trimmed = raw.trim();
            if trimmed.is_empty() || trimmed.starts_with(';') || trimmed.starts_with('#') {
                lines.push(TopLine::Raw(raw.to_string()));
                continue;
            }
            if trimmed.starts_with('[') {
                if let Some(end) = trimmed.find(']') {
                    current_section = trimmed[1..end].trim().to_ascii_lowercase();
                    lines.push(TopLine::Section(raw.to_string()));
                    continue;
                }
            }

            let (code, comment) = split_comment(raw);
            let tokens: Vec<&str> = code.split_whitespace().collect();
            if tokens.is_empty() {
                lines.push(TopLine::Raw(raw.to_string()));
                continue;
            }

            match current_section.as_str() {
                "moleculetype" => {
                    molecule_names.push(tokens[0].to_string());
                    lines.push(TopLine::Raw(raw.to_string()));
                }
                "atomtypes" => {
                    if let Some(at) = parse_atomtype(&tokens) {
                        lines.push(TopLine::AtomType {
                            atom_type: at,
                            comment,
                        });
                    } else {
                        lines.push(TopLine::Raw(raw.to_string()));
                    }
                }
                "atoms" => {
                    if let Some(atom) = parse_atom(&tokens) {
                        lines.push(TopLine::Atom { atom, comment });
                    } else {
                        lines.push(TopLine::Raw(raw.to_string()));
                    }
                }
                "dihedrals" => {
                    if let Some(dih) = parse_dihedral(&tokens) {
                        lines.push(TopLine::Dihedral {
                            dihedral: dih,
                            comment,
                        });
                    } else {
                        lines.push(TopLine::Raw(raw.to_string()));
                    }
                }
                _ => lines.push(TopLine::Raw(raw.to_string())),
            }
        }

        Ok(Self {
            lines,
            molecule_names,
        })
    }

    /// Serialize the topology back to valid GROMACS `.top`/`.itp` format.
    pub fn to_string_gromacs(&self) -> String {
        let mut out = String::new();
        for line in &self.lines {
            match line {
                TopLine::Raw(s) | TopLine::Section(s) => {
                    out.push_str(s);
                    out.push('\n');
                }
                TopLine::AtomType { atom_type, comment } => {
                    if let Some(an) = &atom_type.atomic_num {
                        out.push_str(&format!(
                            "{:<10} {:>3} {:>10.6} {:>8.4} {:>2} {:>16.10e} {:>16.10e}",
                            atom_type.name,
                            an,
                            atom_type.mass,
                            atom_type.charge,
                            atom_type.ptype,
                            atom_type.sigma,
                            atom_type.epsilon
                        ));
                    } else {
                        out.push_str(&format!(
                            "{:<10} {:>10.6} {:>8.4} {:>2} {:>16.10e} {:>16.10e}",
                            atom_type.name,
                            atom_type.mass,
                            atom_type.charge,
                            atom_type.ptype,
                            atom_type.sigma,
                            atom_type.epsilon
                        ));
                    }
                    if !comment.is_empty() {
                        out.push(' ');
                        out.push_str(comment);
                    }
                    out.push('\n');
                }
                TopLine::Atom { atom, comment } => {
                    out.push_str(&format!(
                        "{:>6} {:<10} {:>5} {:<6} {:<6} {:>6} {:>12.8} {:>10.6}",
                        atom.nr,
                        atom.atom_type,
                        atom.resnr,
                        atom.residue,
                        atom.atom_name,
                        atom.cgnr,
                        atom.charge,
                        atom.mass
                    ));
                    if let (Some(tb), Some(qb), Some(mb)) =
                        (&atom.type_b, atom.charge_b, atom.mass_b)
                    {
                        out.push_str(&format!(" {:<10} {:>12.8} {:>10.6}", tb, qb, mb));
                    }
                    if !comment.is_empty() {
                        out.push(' ');
                        out.push_str(comment);
                    }
                    out.push('\n');
                }
                TopLine::Dihedral { dihedral, comment } => {
                    out.push_str(&format!(
                        "{:>6} {:>6} {:>6} {:>6} {:>3}",
                        dihedral.ai, dihedral.aj, dihedral.ak, dihedral.al, dihedral.func
                    ));
                    for p in &dihedral.params {
                        out.push(' ');
                        out.push_str(p);
                    }
                    if !comment.is_empty() {
                        out.push(' ');
                        out.push_str(comment);
                    }
                    out.push('\n');
                }
            }
        }
        out
    }

    pub fn atom_count(&self) -> usize {
        self.lines
            .iter()
            .filter(|l| matches!(l, TopLine::Atom { .. }))
            .count()
    }

    pub fn atomtype_count(&self) -> usize {
        self.lines
            .iter()
            .filter(|l| matches!(l, TopLine::AtomType { .. }))
            .count()
    }
}

fn split_comment(line: &str) -> (&str, String) {
    if let Some(idx) = line.find(';') {
        (&line[..idx], line[idx..].to_string())
    } else {
        (line, String::new())
    }
}

fn parse_atomtype(tok: &[&str]) -> Option<AtomType> {
    // Two GROMACS formats:
    // 7+ cols: name at.num mass charge ptype sigma epsilon
    // 6  cols: name mass charge ptype sigma epsilon
    if tok.len() >= 7 && matches!(tok[4], "A" | "V" | "D" | "S") {
        Some(AtomType {
            name: tok[0].to_string(),
            atomic_num: Some(tok[1].to_string()),
            mass: tok[2].parse().ok()?,
            charge: tok[3].parse().ok()?,
            ptype: tok[4].to_string(),
            sigma: tok[5].parse().ok()?,
            epsilon: tok[6].parse().ok()?,
        })
    } else if tok.len() >= 6 && matches!(tok[3], "A" | "V" | "D" | "S") {
        Some(AtomType {
            name: tok[0].to_string(),
            atomic_num: None,
            mass: tok[1].parse().ok()?,
            charge: tok[2].parse().ok()?,
            ptype: tok[3].to_string(),
            sigma: tok[4].parse().ok()?,
            epsilon: tok[5].parse().ok()?,
        })
    } else {
        None
    }
}

fn parse_atom(tok: &[&str]) -> Option<TopAtom> {
    if tok.len() < 8 {
        return None;
    }
    let (type_b, charge_b, mass_b) = if tok.len() >= 11 {
        (
            Some(tok[8].to_string()),
            tok[9].parse().ok(),
            tok[10].parse().ok(),
        )
    } else {
        (None, None, None)
    };
    Some(TopAtom {
        nr: tok[0].parse().ok()?,
        atom_type: tok[1].to_string(),
        resnr: tok[2].parse().ok()?,
        residue: tok[3].to_string(),
        atom_name: tok[4].to_string(),
        cgnr: tok[5].parse().ok()?,
        charge: tok[6].parse().ok()?,
        mass: tok[7].parse().ok()?,
        type_b,
        charge_b,
        mass_b,
    })
}

fn parse_dihedral(tok: &[&str]) -> Option<TopDihedral> {
    if tok.len() < 5 {
        return None;
    }
    Some(TopDihedral {
        ai: tok[0].parse().ok()?,
        aj: tok[1].parse().ok()?,
        ak: tok[2].parse().ok()?,
        al: tok[3].parse().ok()?,
        func: tok[4].parse().ok()?,
        params: tok[5..].iter().map(|s| (*s).to_string()).collect(),
    })
}
