//! # `rustfep-core`
//!
//! High-performance, WASM-compatible statistical mechanics core and closed-loop adaptive
//! FEP accelerator for GROMACS / OpenMM / AMBER alchemical free-energy calculations.

pub mod controllers;
pub mod diagnostics;
pub mod error;
pub mod estimators;
pub mod linalg;
pub mod network;
pub mod parser;
pub mod provenance;
pub mod report;
pub mod timeseries;
pub mod topology_split;
pub mod units;
