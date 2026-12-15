//! cojo_fast as a library: GCTA-COJO's steps for other tools that run them inside their own flow
//! (pwcoco_fast's default mode is one). The program (`src/main.rs`) does not use this library: it
//! is built from the same source files as before, so the library changes nothing it computes or
//! prints.
//!
//! The interface is the set of items re-exported below, and nothing else (AGENTS.md, "The library
//! interface"):
//!
//! * the panel: [`PanelBase::load_for`] (the PLINK files, with the variants of the names given),
//!   [`Panel::new`] (the samples and variants a run keeps, from [`Opts`]);
//! * matching: [`read_and_match`] (a summary-statistics file in GCTA's `.ma` format, as text,
//!   against a [`Panel`]: allele and frequency checks, `--maf`, the phenotypic variance and the
//!   effective N), giving [`Matched`] (its [`Data`]) or a [`MatchError`];
//! * selection and conditioning: [`Engine::new`] on that [`Data`] with [`Params`],
//!   [`Engine::stepwise_slct`] ([`SelectOutcome`]) and [`Engine::massoc_cond`] ([`Triple`]);
//! * output: [`cond_output`] (the rows of a `.cma.cojo` file);
//! * [`Log`], the lines a step writes to the log.
//!
//! Every other item of the source is internal and may change in any release. The numbers are those
//! of the program with the same options (its default mode: three errors of GCTA corrected,
//! docs/CORRECTIONS.md).
#![allow(dead_code, unused_imports)]

mod cojo;
mod fmtg;
mod kernels;
mod panel;
mod prof;
mod run;
mod sparse;

pub use cojo::{Data, Engine, Params, SelectOutcome, Triple};
pub use run::{cond_output, read_and_match, Log, MatchError, Matched, Opts, Panel, PanelBase};
