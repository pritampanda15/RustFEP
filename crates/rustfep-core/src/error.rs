use thiserror::Error;

/// Unified error type for RustFEP operations.
#[derive(Debug, Error)]
pub enum FepError {
    #[error("invalid input: {0}")]
    InvalidInput(String),

    #[error("parse error: {0}")]
    Parse(String),

    #[error("numerical failure: {0}")]
    Numerical(String),

    #[error("convergence failure: {0}")]
    Convergence(String),

    #[error("degenerate overlap: {0}")]
    DegenerateOverlap(String),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
}

pub type Result<T> = std::result::Result<T, FepError>;
