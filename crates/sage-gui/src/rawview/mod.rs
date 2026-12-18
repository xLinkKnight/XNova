//! The raw-data viewer: a web page in the default browser, served by
//! sage-gui on 127.0.0.1 (like xiVIEW), laid out like GNPS2's Bruker timsTOF
//! Viewer. Three parts:
//!
//! * **Raw data** ([`run`]): a timsTOF run's heat maps (RT x m/z, RT x 1/K0,
//!   m/z x 1/K0) binned from its raw ion events, its spectra, and the XIC,
//!   mobilogram and RT x 1/K0 slice of any m/z.
//! * **Results on the raw data** ([`results`]): a results folder's
//!   identifications drawn over the maps, and each PSM's or CSM's precursor
//!   (MS1 isotope envelope, XIC, mobilogram with its fitted peak) and
//!   annotated MS2.
//! * **Results table** ([`table`]): every column of the result tables, with
//!   filters, sorting and export.
//!
//! [`server`] answers the page; the page itself is in `page/`.

pub mod envelope;
pub mod go;
mod picker;
pub mod results;
pub mod run;
pub mod server;
pub mod table;
