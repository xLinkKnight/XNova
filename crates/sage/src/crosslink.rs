//! Chemical crosslinking (XL-MS) search for **non-cleavable** reagents
//! (DSS, BS3, DSG, BS2G, ...).
//!
//! # Approach
//!
//! A crosslinked spectrum-match (CSM) explains one MS2 spectrum with *two*
//! peptides joined by a linker (or one peptide joined to itself, a "loop-link").
//! Enumerating all peptide pairs is quadratic in database size, so the search
//! is split in two stages, both of which reuse Sage's existing fragment index:
//!
//! 1. **Seed search.** The spectrum is searched against the fragment index with
//!    a very wide precursor window (every peptide that could be one half of the
//!    pair). Each chain of a crosslinked peptide still produces many ordinary,
//!    unshifted b/y ions, so the linear peptides that explain the most peaks
//!    are good seeds. The top `candidates` seeds are kept.
//! 2. **Partner lookup.** For each seed `A`, the partner mass is fixed by the
//!    precursor: `m(B) = M - m(A) - m(linker)`. Peptides are stored sorted by
//!    mass, so partners are found with a binary search. Every (seed, partner)
//!    pair, and every pair of reactive residues, is then scored.
//!
//! # Fragment ion model
//!
//! For chain `A` linked at residue `i` to chain `B`, every fragment ion of `A`
//! that *contains* residue `i` carries the whole other chain plus the linker:
//! `shift = m(B) + m(linker)`. Ions that don't contain residue `i` are ordinary
//! linear ions. The same holds for `B`. (Loop-links: ions between the two
//! linked residues can't be observed with a single backbone cleavage, and ions
//! containing both carry only the linker mass.)
//!
//! # Scope / limitations
//!
//! * Non-cleavable linkers only. MS-cleavable linkers (DSSO, DSBU) need a
//!   different search strategy (diagnostic-ion doublets).
//! * Mono-links (dead-end/hydrolyzed linker) are *not* handled here; search for
//!   them as an ordinary variable modification (e.g. `K: 156.0786`).
//! * The score is the joint X!Tandem-style hyperscore over both chains.

use crate::crosslink_kernel::{ChainKernel, KernelParams, Survivor};
use crate::database::PeptideIx;
use crate::enzyme::Position;
use crate::ion_series::{IonSeries, Kind};
use crate::mass::{Tolerance, NEUTRON, PROTON};
use crate::modification::Modifications;
use crate::peptide::Peptide;
use crate::scoring::{ScoreType, Scorer};
use crate::spectrum::{select_most_intense_peak, Precursor, ProcessedSpectrum};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};

/// Peptides that explain fewer than this many index fragments are never seeds
const MIN_SEED_PEAKS: u16 = 2;
/// Cleavable mode: chains kept per peptide mass, per side, before pairing
const MAX_CHAINS_PER_SIDE: usize = 10;
/// Safety valve for absurdly wide precursor tolerances
const MAX_PARTNERS_PER_SEED: usize = 5_000;
/// Multivalent search: most linkers per species
pub const MAX_VALENCY: u8 = 4;

#[path = "crosslink_multi.rs"]
mod multi;

fn default_residues() -> String {
    "K".into()
}
fn default_true() -> bool {
    true
}
fn default_candidates() -> usize {
    30
}
fn default_linked_peaks() -> u16 {
    2
}

fn default_linear_search() -> bool {
    true
}

fn default_linear_protein_fdr() -> f32 {
    0.01
}

fn default_chain_survivors() -> usize {
    20_000
}
fn default_chain_peaks() -> u16 {
    3
}

/// Mass remnants ("stubs") left on each peptide when an MS-cleavable linker
/// breaks in the collision cell. One cleavage leaves the short stub on one
/// peptide and the long stub on the other, so a short and a long stub sum to
/// the linker mass.
///
/// DSSO: short = alkene 54.01056, long = sulfenic acid 103.99320 (doublet
/// spacing 49.98264); `alt` may hold the unsaturated thiol 85.98264 (sulfenic
/// acid - H2O). DSBU: 85.05276 / 111.03203.
///
/// Asymmetric linkers leave different stubs depending on the arm: `short`,
/// `long` and `alt` then describe the first arm and `other` the second. A
/// cleavage leaves one arm's short stub and the other arm's long stub, so
/// `short + other.long` and `other.short + long` both equal the linker mass
/// (cliXlink: 54.01056 + 213.04596 = 163.06333 + 103.99320 = 267.05653).
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CleavableStubs {
    pub short: f32,
    pub long: f32,
    /// Additional observed stub masses (e.g. DSSO's 85.98264)
    #[serde(default)]
    pub alt: Vec<f32>,
    /// Asymmetric linkers: the stubs of the second arm; absent when both arms
    /// leave the same stubs
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub other: Option<ArmStubs>,
}

/// The stubs one arm of an MS-cleavable linker can leave on its peptide
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct ArmStubs {
    pub short: f32,
    pub long: f32,
    #[serde(default)]
    pub alt: Vec<f32>,
}

impl ArmStubs {
    /// Spacing of the doublet (short / long stub) of a peptide on this arm
    pub fn delta(&self) -> f32 {
        self.long - self.short
    }

    /// Every stub mass of this arm
    pub fn all(&self) -> Vec<f32> {
        [self.short, self.long].into_iter().chain(self.alt.iter().copied()).collect()
    }
}

impl CleavableStubs {
    /// The stubs of each arm: one entry when both arms are alike, two for an
    /// asymmetric linker (first arm, second arm)
    pub fn arms(&self) -> Vec<ArmStubs> {
        let first = ArmStubs { short: self.short, long: self.long, alt: self.alt.clone() };
        match &self.other {
            None => vec![first],
            Some(second) => vec![first, second.clone()],
        }
    }

    /// Ways to place the arms on (peptide a, peptide b), as indices into
    /// [`CleavableStubs::arms`]: an asymmetric linker may sit either way round
    pub fn arm_pairs(&self) -> Vec<(usize, usize)> {
        if self.other.is_some() {
            vec![(0, 1), (1, 0)]
        } else {
            vec![(0, 0)]
        }
    }
}

/// Common reagents. Selecting one fixes the linker mass (and, for cleavable
/// reagents, the stub masses; for heterobifunctional ones, the two sites).
#[derive(Copy, Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Reagent {
    Dss,
    Bs3,
    Dsg,
    Bs2g,
    Dsso,
    Dsbu,
    /// Disuccinimidyl diacetic urea (ureido-2,2'-diacetic acid bis-NHS ester):
    /// DSBU's MS-cleavable urea with C2 arms
    Dsau,
    /// Disuccinimidyl dipropionic urea (ureido-3,3'-dipropionic acid bis-NHS
    /// ester): DSBU's MS-cleavable urea with C3 arms
    Dspu,
    /// Zero-length carbodiimide: amide bond between an amine and a carboxyl
    Edc,
    /// Zero-length triazine coupling reagent, same chemistry as EDC
    Dmtmm,
    /// Asymmetric MS-cleavable sulfoxide with an alkyne handle for click
    /// enrichment (XLMOD:02253; PMID 31593346)
    Clixlink,
    /// Disuccinimidyl phenyl phosphonic acid (DSPP): non-cleavable, its
    /// phosphonic acid enriches crosslinked peptides by IMAC (XLMOD:02258,
    /// UNIMOD:2058; Steigenberger et al. 2019, PMC6764163)
    Phox,
    /// tert-Butyl disuccinimidyl phenyl phosphonate (tBu-PhoX): PhoX with its
    /// phosphonate masked by two tert-butyl groups, so it enters cells. The
    /// TFA step before IMAC removes them, which leaves PhoX's crosslink
    /// (UNIMOD:2058 "DSPP/TBDSPP"; Jiang et al. 2022, doi:10.1002/anie.202113937)
    Tbdspp,
    /// Succinimidyl 4,4'-azipentanoate (and sulfo-SDA): an NHS ester on one
    /// end, a diazirine on the other that UV light turns into a carbene,
    /// which reacts with any residue (XLMOD:02134)
    Sda,
    /// Transglutaminase 2 (tissue transglutaminase): the enzyme joins a
    /// lysine's side-chain amine to a glutamine's side-chain amide, an
    /// ε-(γ-glutamyl)lysine isopeptide bond, and releases NH3: no linker atoms,
    /// -17.0265 Da, always lysine to glutamine
    Tg2,
    /// A disulfide bond: two cysteines joined by their sulfur atoms, two
    /// hydrogens lost (-2.01565 Da). Always cysteine to cysteine, never a
    /// terminus, whatever `residues` and `protein_nterm` say. HCD and CID
    /// break it seldom and weakly, so it is searched as non-cleavable (the
    /// ions of a broken bond can be matched too:
    /// [`CrosslinkSettings::cleaved_disulfide_ions`]); ETD breaks it first
    /// ([`CrosslinkSettings::disulfide_etd`])
    Disulfide,
}

/// Zero-length amide bond formation releases one water
const ZERO_LENGTH: f32 = -18.010565;

/// A disulfide bond: two hydrogens lost (H-2)
pub const DISULFIDE: f32 = -2.01565;

/// A hydrogen atom
const HYDROGEN: f32 = 1.007825;

/// What a cysteine of a disulfide carries, against its free thiol, once the
/// bond broke in HCD or CID (Lu et al., Nat Methods 2015, pLink-SS; Dong et
/// al., J Proteome Res 2021, NISTmAb): an S-S cleavage leaves a thiol (+0)
/// on one cysteine and a thioaldehyde (-2H) on the other, a C-S cleavage a
/// persulfide (+S) and a dehydroalanine (-H2S). Each pair sums to the bond.
pub const CLEAVED_CYSTEINE: [f32; 4] = [0.0, -2.01565, 31.97207, -33.98772];

/// What a cysteine of a disulfide carries once ETD broke the bond: the
/// electron it takes leaves a thiol (+0) on one cysteine and a thiyl radical
/// (-H) on the other. Together they hold one hydrogen more than the bond,
/// from the electron and a proton.
pub const RELEASED_CYSTEINE: [f32; 2] = [0.0, -HYDROGEN];

/// What a diazirine's carbene reacts with: every amino acid
pub const SDA_CARBENE: &str = "ACDEFGHIKLMNPQRSTVWY";

/// Does a linker end with these residues take any amino acid (SDA's carbene)?
pub fn takes_any_residue(residues: &str) -> bool {
    SDA_CARBENE.chars().all(|c| residues.contains(c))
}

/// Link-site role: can react with the linker's first end ([`CrosslinkSettings::site1`])
pub const SITE1: u8 = 1;
/// Link-site role: can react with the linker's second end ([`CrosslinkSettings::site2`])
pub const SITE2: u8 = 2;

/// Can a site with roles `a` be linked to a site with roles `b`? One must take
/// the first end of the linker and the other the second.
pub fn pairable(a: u8, b: u8) -> bool {
    (a & SITE1 != 0 && b & SITE2 != 0) || (a & SITE2 != 0 && b & SITE1 != 0)
}

/// Where an amine wins a tie of scores between link sites (see
/// [`CrosslinkSettings::favor_lysine`]): the link-site roles of the linker
/// ends that favour amines, and of those, the ends that take the protein
/// N-terminus
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AmineFavor {
    roles: u8,
    nterm: u8,
}

impl AmineFavor {
    /// The ends of `settings`' linker that favour amines: none with
    /// `favor_lysine` off, else each end that reacts with K and also with S,
    /// T or Y, and with nothing else (an NHS ester). EDC's and DMTMM's amine
    /// end has no S, T or Y to choose against; SDA's carbene end takes any
    /// residue and favours none.
    pub fn of(settings: &CrosslinkSettings) -> Self {
        if !settings.favor_lysine {
            return Self::default();
        }
        let amine = |spec: &str| {
            let letters = spec.bytes().filter(u8::is_ascii_uppercase).collect::<Vec<_>>();
            letters.contains(&b'K')
                && letters.iter().any(|c| b"STY".contains(c))
                && letters.iter().all(|c| b"KSTY".contains(c))
        };
        let mut favor = Self::default();
        match settings.hetero_sites() {
            None => {
                if amine(settings.link_residues()) {
                    favor.roles = SITE1 | SITE2;
                    if settings.links_protein_nterm() {
                        favor.nterm = SITE1 | SITE2;
                    }
                }
            }
            Some((site1, site2)) => {
                for (spec, role) in [(&site1, SITE1), (&site2, SITE2)] {
                    if amine(spec) {
                        favor.roles |= role;
                        if spec.contains('[') {
                            favor.nterm |= role;
                        }
                    }
                }
            }
        }
        favor
    }

    /// Does any end favour amines?
    pub fn any(self) -> bool {
        self.roles != 0
    }

    /// Is `site` of `peptide`, taking the linker end(s) of `role`, an amine
    /// that end favours: a K, or the free protein N-terminus (residue 0 of a
    /// protein N-terminal peptide) where that end takes it?
    pub fn at(self, peptide: &Peptide, site: usize, role: u8) -> bool {
        role & self.roles != 0
            && (peptide.sequence.get(site) == Some(&b'K')
                || (site == 0
                    && role & self.nterm != 0
                    && matches!(peptide.position, Position::Nterm | Position::Full)
                    && peptide.nterm.is_none()))
    }

    /// Amine ends of a link from `site_a` of `a` to `site_b` of `b` (roles as
    /// [`CrosslinkSettings::link_site_roles`] gives them), at the assignment
    /// of the linker's two ends that has the most
    pub fn ends(self, a: &Peptide, site_a: usize, roles_a: u8, b: &Peptide, site_b: usize, roles_b: u8) -> u8 {
        if self.roles == 0 {
            return 0;
        }
        [(SITE1, SITE2), (SITE2, SITE1)]
            .into_iter()
            .filter(|&(ra, rb)| roles_a & ra != 0 && roles_b & rb != 0)
            .map(|(ra, rb)| self.at(a, site_a, ra) as u8 + self.at(b, site_b, rb) as u8)
            .max()
            .unwrap_or(0)
    }
}

impl Reagent {
    pub fn mass(self) -> f32 {
        match self {
            Reagent::Dss | Reagent::Bs3 => 138.06808,
            Reagent::Dsg | Reagent::Bs2g => 96.02113,
            Reagent::Dsso => 158.00376,
            Reagent::Dsbu => 196.08479,
            // C5H4N2O3 and C7H8N2O3: DSBU's C9H12N2O3 with shorter arms
            Reagent::Dsau => 140.02219,
            Reagent::Dspu => 168.05349,
            Reagent::Edc | Reagent::Dmtmm => ZERO_LENGTH,
            // C12H13NO4S
            Reagent::Clixlink => 267.05653,
            // C8H3O5P
            Reagent::Phox | Reagent::Tbdspp => 209.97181,
            // C5H6O: the carbene keeps the hydrogen of the bond it inserts into
            Reagent::Sda => 82.04186,
            // isopeptide bond: NH3 released
            Reagent::Tg2 => -AMMONIA,
            Reagent::Disulfide => DISULFIDE,
        }
    }

    /// The reagent's usual name
    pub fn name(self) -> &'static str {
        match self {
            Reagent::Dss => "DSS",
            Reagent::Bs3 => "BS3",
            Reagent::Dsg => "DSG",
            Reagent::Bs2g => "BS2G",
            Reagent::Dsso => "DSSO",
            Reagent::Dsbu => "DSBU",
            Reagent::Dsau => "DSAU",
            Reagent::Dspu => "DSPU",
            Reagent::Edc => "EDC",
            Reagent::Dmtmm => "DMTMM",
            Reagent::Clixlink => "cliXlink",
            Reagent::Phox => "PhoX",
            Reagent::Tbdspp => "TBDSPP",
            Reagent::Sda => "SDA",
            Reagent::Tg2 => "TG2",
            Reagent::Disulfide => "disulfide",
        }
    }

    /// `(site1, site2)` for reagents whose two ends react with different groups
    pub fn sites(self) -> Option<(&'static str, &'static str)> {
        match self {
            // amine (Lys, protein N-terminus) to carboxyl (Asp, Glu, protein C-terminus)
            Reagent::Edc | Reagent::Dmtmm => Some(("K[", "DE]")),
            // NHS ester (amines and the weaker S, T, Y) to the diazirine's
            // carbene, which takes any residue
            Reagent::Sda => Some(("KSTY[", SDA_CARBENE)),
            // a lysine's amine to a glutamine's amide
            Reagent::Tg2 => Some(("K", "Q")),
            _ => None,
        }
    }

    pub fn stubs(self) -> Option<CleavableStubs> {
        match self {
            Reagent::Dsso => Some(CleavableStubs {
                short: 54.01056,
                long: 103.99320,
                alt: vec![85.98264],
                other: None,
            }),
            Reagent::Dsbu => Some(CleavableStubs {
                short: 85.05276,
                long: 111.03203,
                alt: vec![],
                other: None,
            }),
            // The urea breaks on either side, as DSBU's: one arm keeps an amine
            // (-CO-(CH2)n-NH2), the other an isocyanate (-CO-(CH2)n-NCO), 25.979
            // Da apart. DSAU (n = 1): C2H3NO / C3HNO2. DSPU (n = 2): C3H5NO / C4H3NO2.
            Reagent::Dsau => Some(CleavableStubs {
                short: 57.02146,
                long: 83.00073,
                alt: vec![],
                other: None,
            }),
            Reagent::Dspu => Some(CleavableStubs {
                short: 71.03711,
                long: 97.01638,
                alt: vec![],
                other: None,
            }),
            // Sulfoxide cleavage on either side, as for DSSO: one arm keeps an
            // alkene, the other a sulfenic acid (or the thiol, after losing water).
            // Plain arm: C3H2O / C3H4O2S / C3H2OS. Alkyne-tagged arm:
            // C9H9NO2 / C9H11NO3S / C9H9NO2S.
            Reagent::Clixlink => Some(CleavableStubs {
                short: 54.01056,
                long: 103.99320,
                alt: vec![85.98264],
                other: Some(ArmStubs {
                    short: 163.06333,
                    long: 213.04596,
                    alt: vec![195.03540],
                }),
            }),
            _ => None,
        }
    }

    /// The diagnostic ions a lysine linked by this reagent leaves in HCD spectra
    /// (Steigenberger et al., Int J Mass Spectrom 2019, doi:10.1016/j.ijms.2019.116184).
    /// Two carry a bonus, where it was measured to help: IM-NH3 of DSS, BS3,
    /// DSG and BS2G, and K+thiol-NH3 of DSSO and cliXlink; the others are
    /// shown only. EDC, DMTMM and SDA have none.
    pub fn linker_ions(self) -> Vec<LinkerIon> {
        let mut ions = match self {
            Reagent::Dss | Reagent::Bs3 | Reagent::Dsg | Reagent::Bs2g | Reagent::Phox | Reagent::Tbdspp => {
                amide_linker_ions(self.mass())
            }
            Reagent::Dsso => stub_linker_ions(&[(54.01056, "alkene"), (85.98264, "thiol"), (103.99320, "sulfenic acid")]),
            Reagent::Dsbu => stub_linker_ions(&[(85.05276, "Bu"), (111.03203, "BuUr")]),
            Reagent::Dsau => stub_linker_ions(&[(57.02146, "amine"), (83.00073, "isocyanate")]),
            Reagent::Dspu => stub_linker_ions(&[(71.03711, "amine"), (97.01638, "isocyanate")]),
            Reagent::Clixlink => stub_linker_ions(&[
                (54.01056, "alkene"),
                (85.98264, "thiol"),
                (103.99320, "sulfenic acid"),
                (163.06333, "tagged alkene"),
                (195.03540, "tagged thiol"),
                (213.04596, "tagged sulfenic acid"),
            ]),
            Reagent::Tg2 => isopeptide_ions(),
            Reagent::Disulfide => released_peptide_ions(),
            Reagent::Edc | Reagent::Dmtmm | Reagent::Sda => Vec::new(),
        };
        // A bonus only where it was measured to help (CROSSLINKING.md,
        // "Diagnostic ions"): IM-NH3 of the NHS esters (on HEK293T BS3
        // entrapment searches, 1% more CSMs at the same false share; on the
        // PhoX searches of PXD018189 with shuffled twins, 11% more unique
        // crosslinks in a five-protein mix and 13% more two-peptide ones in a
        // HeLa lysate, none on a twin; M1-M3 raised the false share) and
        // DSSO's K+thiol-NH3 (on the ribosome library and its HEK mixes, 1%
        // more unique crosslinks at a lower true FDR), with cliXlink's
        // DSSO-like arm. Every other ion is shown only.
        let bonus = match self {
            Reagent::Dss | Reagent::Bs3 | Reagent::Dsg | Reagent::Bs2g | Reagent::Phox | Reagent::Tbdspp => {
                Some(("IM-NH3", 4.0))
            }
            Reagent::Dsso | Reagent::Clixlink => Some(("K+thiol-NH3", 3.0)),
            _ => None,
        };
        if let Some((name, bonus)) = bonus {
            ions.iter_mut().filter(|i| i.name == name).for_each(|i| i.bonus = bonus);
        }
        ions
    }
}

/// TG2's K-Q isopeptide: the immonium ion of the linked residue pair (the
/// lysine immonium carrying the glutamine residue, or the glutamine
/// immonium carrying the lysine residue: the same C10H18N3O2+) and its NH3
/// loss, and the two peptides the isopeptide bond releases when it breaks in
/// the collision cell, as Schopfer, Onder & Lockridge saw (PLoS ONE 2021,
/// doi:10.1371/journal.pone.0254450): the lysine peptide whole, the glutamine
/// peptide less NH3
fn isopeptide_ions() -> Vec<LinkerIon> {
    let ion = |name: &str, mass: f32, kind: LinkerIonKind, description: &str| LinkerIon {
        name: name.into(),
        mass,
        kind,
        bonus: 0.0,
        description: description.into(),
    };
    // lysine immonium + glutamine residue (C5H8N2O2) - NH3
    let kq = LYSINE_IMMONIUM + 128.05858 - AMMONIA;
    vec![
        ion("KQ", kq, LinkerIonKind::Ion, "K-Q isopeptide immonium ion, C10H18N3O2+"),
        ion("KQ-NH3", kq - AMMONIA, LinkerIonKind::Ion, "KQ - NH3, C10H15N2O2+"),
        ion("P", 0.0, LinkerIonKind::Partner, "a peptide released whole by the isopeptide bond breaking (the lysine peptide)"),
        ion("P-NH3", -AMMONIA, LinkerIonKind::Partner, "a peptide released by the isopeptide bond breaking, less NH3 (the glutamine peptide)"),
    ]
}

/// A disulfide's p ions (pLink-SS): each peptide released whole when the bond
/// breaks, its cysteine in one of the forms of [`CLEAVED_CYSTEINE`] (HCD,
/// CID) or [`RELEASED_CYSTEINE`] (ETD). No low-mass ion is known to mark a
/// disulfide.
fn released_peptide_ions() -> Vec<LinkerIon> {
    let ion = |name: &str, mass: f32, description: &str| LinkerIon {
        name: name.into(),
        mass,
        kind: LinkerIonKind::Partner,
        bonus: 0.0,
        description: description.into(),
    };
    vec![
        ion("P", 0.0, "a peptide released whole, its cysteine a thiol (S-S broken: HCD, CID, ETD)"),
        ion("P-2H", CLEAVED_CYSTEINE[1], "a peptide released whole, its cysteine a thioaldehyde (S-S broken: HCD, CID)"),
        ion("P+S", CLEAVED_CYSTEINE[2], "a peptide released whole, its cysteine a persulfide (C-S broken: HCD, CID)"),
        ion("P-H2S", CLEAVED_CYSTEINE[3], "a peptide released whole, its cysteine a dehydroalanine (C-S broken: HCD, CID)"),
        ion("P-H", RELEASED_CYSTEINE[1], "a peptide released whole, its cysteine a thiyl radical (S-S broken: ETD)"),
    ]
}

/// Lysine immonium ion, C5H13N2+ (m/z)
pub const LYSINE_IMMONIUM: f32 = 101.10732;
/// The lysine immonium ion's neutral mass, C5H12N2
const LYSINE_IMMONIUM_NEUTRAL: f32 = 100.10005;
const AMMONIA: f32 = 17.02655;
/// Tetrahydropyridine, C5H9N: the lysine side chain closed into a ring
const TETRAHYDROPYRIDINE: f32 = 83.07350;

/// The ions of a lysine linked by a non-cleavable NHS ester with bridge mass
/// `x` (Steigenberger 2019, Fig. 4): M1 to M3 at fixed m/z, and three ions of
/// the pair, which carry the whole other peptide
fn amide_linker_ions(x: f32) -> Vec<LinkerIon> {
    let ion = |name: &str, mass: f32, kind: LinkerIonKind, description: &str| LinkerIon {
        name: name.into(),
        mass,
        kind,
        bonus: 0.0,
        description: description.into(),
    };
    vec![
        ion("M1", LYSINE_IMMONIUM + x - AMMONIA, LinkerIonKind::Ion, "lysine immonium + linker - NH3"),
        ion("M2", LYSINE_IMMONIUM + x, LinkerIonKind::Ion, "lysine immonium + linker"),
        ion("M3", LYSINE_IMMONIUM + x - AMMONIA + TETRAHYDROPYRIDINE, LinkerIonKind::Ion, "M1 + tetrahydropyridine (C5H9N)"),
        ion(
            "IM",
            x + LYSINE_IMMONIUM_NEUTRAL,
            LinkerIonKind::Partner,
            "the lysine immonium of one peptide, still linked to the whole other peptide",
        ),
        ion("IM-NH3", x + LYSINE_IMMONIUM_NEUTRAL - AMMONIA, LinkerIonKind::Partner, "IM - NH3"),
        ion("LC", x, LinkerIonKind::Partner, "the other peptide with the whole linker, cleaved off the lysine"),
    ]
}

/// The ions of a lysine carrying a stub of an MS-cleavable linker: the
/// lysine immonium + stub, and its NH3 loss
fn stub_linker_ions(stubs: &[(f32, &str)]) -> Vec<LinkerIon> {
    stubs
        .iter()
        .flat_map(|&(stub, name)| {
            [
                LinkerIon {
                    name: format!("K+{name}"),
                    mass: LYSINE_IMMONIUM + stub,
                    kind: LinkerIonKind::Ion,
                    bonus: 0.0,
                    description: format!("lysine immonium + {name} stub ({stub})"),
                },
                LinkerIon {
                    name: format!("K+{name}-NH3"),
                    mass: LYSINE_IMMONIUM + stub - AMMONIA,
                    kind: LinkerIonKind::Ion,
                    bonus: 0.0,
                    description: format!("lysine immonium + {name} stub - NH3"),
                },
            ]
        })
        .collect()
}

/// What kind of peak a crosslinker's diagnostic ion is
#[derive(Copy, Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum LinkerIonKind {
    /// A singly charged ion at a fixed m/z (`mass`), whatever the peptides
    #[default]
    Ion,
    /// The other peptide of a pair plus `mass` (neutral), at charges 1 to
    /// the precursor's minus one: a peak that tests the masses of the two
    /// peptides
    Partner,
}

/// A peak a crosslinker leaves in fragment spectra besides the peptides'
/// backbone ions: a diagnostic ion. It is looked for in every reported match
/// (column `diagnostic_ions`, and the annotated spectra) and never needed:
/// a spectrum without it keeps its match. With `diagnostic_scoring` on, its
/// `bonus` is added to the score its match is ranked by for the FDR
/// ([`rank_score`]), alike for targets and decoys.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct LinkerIon {
    /// Short name for the outputs and the annotated spectra (`M3`, `IM-NH3`)
    pub name: String,
    /// `ion`: the singly charged m/z; `partner`: the neutral mass added to
    /// the other peptide
    pub mass: f32,
    #[serde(default)]
    pub kind: LinkerIonKind,
    /// Added to the match's FDR score when the ion is found (with
    /// `diagnostic_scoring`); 0: shown only
    #[serde(default)]
    pub bonus: f32,
    /// What the mass is
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub description: String,
}

/// Which search algorithm / hardware to use for non-cleavable reagents.
///
/// * `cpu`: seed search + partner lookup (default; the validated algorithm)
/// * `reflect`: the data-parallel chain-scoring algorithm, executed on the CPU.
///   A *reference* implementation of the GPU algorithm: slow at proteome scale,
///   but it defines the results the GPU kernel must reproduce
/// * `gpu`: the same algorithm with chain scoring on a GPU (requires building
///   with `--features gpu` and a Vulkan/DX12/Metal device; an error otherwise)
/// * `auto`: `gpu` if available, else `cpu`
///
/// MS-cleavable reagents always use the doublet algorithm on the CPU: it is
/// already cheap and has nothing worth offloading.
#[derive(Copy, Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum Backend {
    #[default]
    Cpu,
    Reflect,
    Gpu,
    Auto,
}

/// The precursors each MS2 spectrum is searched at (`precursors`).
///
/// The instrument records one precursor per MS2 scan, picked while it
/// acquires; for heavy, highly charged crosslinked peptides it is often
/// another isotope peak, another charge, or one of several ions isolated
/// together. The other two choices search more precursors per spectrum and
/// keep its best match; the `precursor` column says which it explains.
#[derive(Copy, Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum PrecursorSource {
    /// The instrument's precursor only
    Instrument,
    /// The default: also those XNova finds in the spectrum's MS1 scans
    /// ([`crate::precursor_finder`]), in Thermo `.raw` and mzML files. Bruker
    /// `.d` files keep the instrument's precursor (on Pol II DSSO timsTOF runs
    /// the finder gave 13% more crosslink-spectrum matches at 1% FDR but 5%
    /// fewer unique crosslinks, for 45% more time and three times the
    /// memory), and MGF files, which have no MS1 scans, too. In Bruker files a
    /// precursor without a charge gets the charges its ion mobility allows.
    #[default]
    Ms1,
    /// Also those listed in `precursor_lists` by another program, such as
    /// PepPre or Bullseye ([`crate::precursor_list`])
    File,
}

impl PrecursorSource {
    pub const ALL: [PrecursorSource; 3] = [PrecursorSource::Instrument, PrecursorSource::Ms1, PrecursorSource::File];

    pub fn key(self) -> &'static str {
        match self {
            PrecursorSource::Instrument => "instrument",
            PrecursorSource::Ms1 => "ms1",
            PrecursorSource::File => "file",
        }
    }
}

/// Crosslinker chemistry and search settings (the `crosslink` block of the
/// Sage JSON configuration)
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct CrosslinkSettings {
    /// Reagent preset (`dss`, `bs3`, `dsg`, `bs2g`, `dsso`, `dsbu`, `dsau`,
    /// `dspu`, `edc`, `dmtmm`, `clixlink`, `phox`, `tbdspp`, `sda`, `tg2`,
    /// `disulfide`). Sets the linker mass and, for cleavable reagents, the
    /// stub masses. Default DSS/BS3.
    #[serde(default)]
    pub reagent: Option<Reagent>,
    /// Mass added to the *pair* of peptides when the linker bridges them.
    /// Only for custom reagents; cannot be combined with `reagent`.
    #[serde(default)]
    pub mass: Option<f32>,
    /// Custom MS-cleavable stub masses. With a cleavable `reagent` (DSSO, DSBU)
    /// they replace its preset stubs; not allowed with a non-cleavable one.
    #[serde(default)]
    pub cleavable: Option<CleavableStubs>,
    /// Residues the linker can react with (both ends alike). A `disulfide`
    /// always links cysteines, whatever this says.
    #[serde(default = "default_residues")]
    pub residues: String,
    /// Heterobifunctional chemistry: what the *first* end reacts with, as
    /// residue letters plus `[` for the protein N-terminus and `]` for the
    /// protein C-terminus (EDC/DMTMM: `"K["`). Needs `site2`; replaces
    /// `residues` and `protein_nterm`. A link always joins a site1 group to a
    /// site2 group.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub site1: Option<String>,
    /// Heterobifunctional chemistry: what the *second* end reacts with
    /// (EDC/DMTMM: `"DE]"`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub site2: Option<String>,
    /// Allow the linker to react with the protein N-terminal amine (never a
    /// `disulfide`)
    #[serde(default = "default_true")]
    pub protein_nterm: bool,
    /// Allow linking the C-terminal residue of a peptide that is not at the
    /// protein C-terminus. Normally false: a crosslinked K/R is not cleaved
    /// by trypsin, so it can't be the C-terminal residue of an internal peptide.
    /// A `disulfide` blocks no protease, and always allows it.
    #[serde(default)]
    pub allow_cterm_residue: bool,
    /// When a K (or the free protein N-terminus) and an S, T or Y explain a
    /// spectrum equally well, link the K. NHS esters react mostly with
    /// amines, and a spectrum without ions between the two residues cannot
    /// tell them apart; without this the residue nearer the peptide's
    /// N-terminus wins the tie. Only ties change, no score does, and only at
    /// linker ends that react with K and S, T or Y and nothing else (see
    /// [`AmineFavor`]). On two HEK293T BS3 runs searched with residues KSTY
    /// and `min_linked_peaks` 0, a fifth of the CSMs at 1% FDR had such a
    /// tie, and settling it on the K put 6 points more of pLink 3's CSMs
    /// (searched with K only) at pLink's sites. On unless set to `false`.
    #[serde(default = "default_true")]
    pub favor_lysine: bool,
    /// Also search for loop-links (both ends of the linker on one peptide)
    #[serde(default = "default_true")]
    pub loop_links: bool,
    /// Multivalent crosslinks: also search species held together by 2 up to
    /// this many linkers (2–4): several links between two peptides (`a2b`),
    /// chains and branches of three or more peptides (`a1b1c`), copies of one
    /// peptide (`a2a`, `a1a1b`). Non-cleavable and MS-cleavable linkers. The search space
    /// grows steeply; meant for small protein sets. `None`: off.
    #[serde(default)]
    pub multivalent: Option<u8>,
    /// Number of top-scoring linear peptides per spectrum used as seeds
    #[serde(default = "default_candidates")]
    pub candidates: usize,
    /// Minimum matched fragment ions required on *each* chain
    #[serde(default = "default_chain_peaks")]
    pub min_chain_peaks: u16,
    /// MS-cleavable linkers only: demand a doublet (two of its stub peaks)
    /// of *both* peptides. Default: a doublet of one peptide; the partner's
    /// mass follows from the precursor, and its stub peaks are counted as
    /// evidence (`stub_peaks`) but not required (asymmetric linkers: one
    /// stub peak of the partner's own arm is)
    #[serde(default)]
    pub require_complete_doublets: bool,
    /// Learn each run's precursor mass error from the confident matches of a
    /// first pass, and accept only matches within the central 99% of it
    /// (centre +- 2.58 robust standard deviations). Random matches spread
    /// over the whole precursor tolerance, true ones do not; an uncalibrated
    /// run is centred off zero. Matches outside keep their row with q = 1.
    /// On unless set to `false`.
    #[serde(default = "default_true")]
    pub precursor_window: bool,
    /// Check each two-peptide match's retention time against a model of the
    /// pair's retention time learned from the run's confident pairs
    /// ([`retention_time_check`]): a match more than
    /// [`RT_OUTLIER_SIGMAS`] robust standard deviations off keeps its row
    /// with q = 1. On unless set to `false`.
    #[serde(default = "default_true")]
    pub retention_time: bool,
    /// Search algorithm / hardware, see [`Backend`]
    #[serde(default)]
    pub backend: Backend,
    /// `reflect`/`gpu` backends: peptides kept after the per-chain filter, per
    /// spectrum and precursor hypothesis (best by chain score). Larger is more
    /// sensitive and slower; a true chain usually ranks far inside the top few hundred.
    #[serde(default = "default_chain_survivors")]
    pub chain_survivors: usize,
    /// Also run an ordinary linear peptide search on the same spectra
    /// (`results.sage.tsv`, `peptides.sage.tsv` and `proteins.sage.tsv` next
    /// to `crosslinks.sage.tsv`). On unless set to `false`.
    #[serde(default = "default_linear_search")]
    pub linear_search: bool,
    /// With `linear_search`: search for crosslinks only among the proteins
    /// the linear search finds (every protein of a target peptide at
    /// `linear_protein_fdr`, PSM and peptide q-value), written to
    /// `LinearProteins.fasta`. Narrows a whole-proteome FASTA to the proteins
    /// in the sample; each spectrum file is then read twice. Off by default.
    #[serde(default)]
    pub linear_proteins: bool,
    /// The q-value cutoff of `linear_proteins`, for PSMs and peptides
    #[serde(default = "default_linear_protein_fdr")]
    pub linear_protein_fdr: f32,
    /// With `linear_search`: search for crosslinks only the MS2 spectra
    /// without a linear peptide-spectrum match (rank 1, target) at
    /// `linear_spectrum_fdr`: a spectrum a linear peptide explains is taken
    /// not to be a crosslink. The linear search runs on every file first, as
    /// with `linear_proteins` (with or without it); each file is read twice.
    /// Off by default.
    #[serde(default)]
    pub skip_linear_spectra: bool,
    /// The PSM q-value cutoff of `skip_linear_spectra`
    #[serde(default = "default_linear_protein_fdr")]
    pub linear_spectrum_fdr: f32,
    /// Non-cleavable linkers: matched fragment ions that carry the linker
    /// (contain the link site; loop-links: both sites) required on *each*
    /// chain. These are the only direct evidence of the link: without them a
    /// correct peptide with any modification of about the linker's mass, or a
    /// strong peptide with a barely matched partner, passes as a crosslink.
    #[serde(default = "default_linked_peaks")]
    pub min_linked_peaks: u16,
    /// The crosslinker's diagnostic ions (see [`LinkerIon`]), at most 32;
    /// absent: the reagent's ([`Reagent::linker_ions`]; none for a custom
    /// `mass`), `[]`: none
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostic_ions: Option<Vec<LinkerIon>>,
    /// Add the `bonus` of each diagnostic ion found to its match's FDR score.
    /// On unless set to `false`.
    #[serde(default = "default_true")]
    pub diagnostic_scoring: bool,
    /// Disulfides (`reagent` `disulfide`): also match the ions of a bond that
    /// broke in the collision cell, as pLink-SS does: the fragments of each
    /// peptide (every ion type searched) that hold its cysteine, without the
    /// partner and in one of the forms of [`CLEAVED_CYSTEINE`] (pb and py
    /// ions; with `disulfide_etd` also [`RELEASED_CYSTEINE`]). They count
    /// with each peptide's other matched ions in its score, for targets and
    /// decoys alike, and none is required. A loop-link's ring, once open,
    /// gives ions that hold one of its cysteines. They are fragments of one
    /// peptide, matched at their monoisotopic peak. Off by default: these
    /// ions are weak (1-5% of the intensity in NIST's NISTmAb spectra), and
    /// on the NISTmAb runs of PRIDE PXD023358 matching them cost 6% (three
    /// Lumos runs) and 24% (three Q Exactive runs) of the crosslink-spectrum
    /// matches at 1% FDR, though on the Lumos runs they found the CH1 bond
    /// (20 matches), whose 7.9 kDa species the default misses. Other
    /// reagents ignore it.
    #[serde(default)]
    pub cleaved_disulfide_ions: bool,
    /// Disulfides in ETD or EThcD spectra (`reagent` `disulfide` only): ETD
    /// breaks the S-S bond before the backbone and releases both peptides,
    /// one with a thiol, the other with a thiyl radical ([`RELEASED_CYSTEINE`]),
    /// as SlinkS uses them (Liu, van Breukelen & Heck, Mol Cell Proteomics
    /// 2014). Each pair is then found from a released peptide's peak, its
    /// partner's mass following from the precursor, and the partner's own
    /// released peak counts as evidence (`stub_peaks`); a pair needs no
    /// linked ions (`min_linked_peaks`). Loop-links release nothing and are
    /// searched as before. For ETD and EThcD spectra only: HCD and CID break
    /// the bond seldom, and most disulfides would be missed. Off by default.
    #[serde(default)]
    pub disulfide_etd: bool,
    /// Also match a heavy fragment ion at the isotope peaks its averagine
    /// envelope makes about as tall as its monoisotopic peak, or taller (up
    /// to [`fragment_isotope_steps`]: one from 0.9 kDa, two from 2.8 kDa,
    /// three from 4.6 kDa). In spectra with few centroids, or centroided at
    /// modest resolution, a fragment of several kDa often lacks its
    /// monoisotopic peak, and deisotoping cannot recover it: it joins a peak
    /// to the next lighter one only when that one is taller. Each ion still
    /// counts once, with its most intense peak. Absent: on for `disulfide`
    /// (NIST's NISTmAb species weigh 2 to 8 kDa, and the monoisotopic peaks
    /// of their linked fragments held 3-40% of the intensity their isotope
    /// peaks held), off for other reagents.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fragment_isotopes: Option<bool>,
    /// The precursors each MS2 spectrum is searched at, see
    /// [`PrecursorSource`]: `ms1` (the default: the instrument's, and the
    /// isotope envelopes XNova finds inside the isolation window of its MS1
    /// scans, as pParse does for pLink), `instrument` (its own only) or `file`
    /// (the instrument's and those of `precursor_lists`). On two HEK293T BS3
    /// runs, `ms1` found 25% more true crosslink-spectrum matches at 1% FDR
    /// than `instrument`, and made the crosslink search 2.7 times as long.
    #[serde(default)]
    pub precursors: PrecursorSource,
    /// `precursors` `file`: the lists, as files or folders (every `.tsv`,
    /// `.csv`, `.txt` and `.ms2` file in a folder and its subfolders): PepPre's
    /// `<run>.precursor.tsv`, Bullseye's `bullseye.pid.ms2`, or a table with
    /// the columns `file`, `scan`, `mz` and `charge` (see
    /// [`crate::precursor_list`])
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub precursor_lists: Vec<String>,
    /// SILAC label modifications (set from the database, not configured): a
    /// labelled residue is still free to react, unlike a modified one
    #[serde(skip)]
    pub labels: Vec<crate::modification::ModId>,
    /// The GPU of the `gpu` / `auto` backends (sage.exe's `--gpu`, not part of
    /// the configuration: it belongs to the computer): its name as
    /// `--gpu-info` lists it, part of it (`RTX 5000`), or `#2` for the second
    /// listed. `None`: the one the driver ranks fastest.
    #[serde(skip)]
    pub gpu_device: Option<String>,
    /// Isotope-labelled crosslinker (quantitative crosslinking): the heavy
    /// form's mass less the light form's, in Da (BS3-d4 and BS2G-d4:
    /// 4.025107, DSS-d12: 12.075321). Every crosslink and loop-link is then
    /// searched with either form (each link is one linker molecule), and both
    /// forms of each identified species are quantified in MS1, as SILAC
    /// channels are. Non-cleavable linkers only. `None`: one linker.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heavy_linker: Option<f32>,
    /// The linker form this search pass uses: 0 for the light form, the
    /// `heavy_linker` difference for the heavy one (set by the search, not
    /// configured); added to [`Self::linker_mass`]
    #[serde(skip)]
    pub linker_shift: f32,
}

/// One deuterium less one protium (Da): BS3-d4 is BS3 + 4 of these
pub const DEUTERIUM_SHIFT: f32 = 1.006_276_7;

impl Default for CrosslinkSettings {
    fn default() -> Self {
        Self {
            reagent: None,
            mass: None,
            cleavable: None,
            residues: default_residues(),
            site1: None,
            site2: None,
            protein_nterm: true,
            allow_cterm_residue: false,
            favor_lysine: true,
            loop_links: true,
            multivalent: None,
            candidates: default_candidates(),
            min_chain_peaks: default_chain_peaks(),
            require_complete_doublets: false,
            precursor_window: true,
            retention_time: true,
            backend: Backend::Cpu,
            chain_survivors: default_chain_survivors(),
            linear_search: default_linear_search(),
            linear_proteins: false,
            linear_protein_fdr: default_linear_protein_fdr(),
            skip_linear_spectra: false,
            linear_spectrum_fdr: default_linear_protein_fdr(),
            min_linked_peaks: default_linked_peaks(),
            diagnostic_ions: None,
            diagnostic_scoring: true,
            cleaved_disulfide_ions: false,
            disulfide_etd: false,
            fragment_isotopes: None,
            precursors: PrecursorSource::Ms1,
            precursor_lists: Vec::new(),
            labels: Vec::new(),
            gpu_device: None,
            heavy_linker: None,
            linker_shift: 0.0,
        }
    }
}

impl CrosslinkSettings {
    /// Mass added to the peptide pair by the linker (DSS/BS3 if nothing is
    /// set), in the linker form of this search pass (`linker_shift`)
    pub fn linker_mass(&self) -> f32 {
        self.mass
            .or(self.reagent.map(Reagent::mass))
            .unwrap_or(Reagent::Dss.mass())
            + self.linker_shift
    }

    /// The linker mass of a match's form (`linker_label`: 0 light, 1 the
    /// heavy form of an isotope-labelled linker)
    pub fn linker_mass_for(&self, linker_label: u8) -> f32 {
        self.linker_mass() + if linker_label == 1 { self.heavy_linker.unwrap_or(0.0) } else { 0.0 }
    }

    /// These settings for the heavy form of an isotope-labelled linker
    /// (`heavy_linker`); `None` without one
    pub fn heavy_form(&self) -> Option<CrosslinkSettings> {
        let shift = self.heavy_linker?;
        Some(CrosslinkSettings { linker_shift: shift, ..self.clone() })
    }

    /// Stub masses if the linker is MS-cleavable
    pub fn stubs(&self) -> Option<CleavableStubs> {
        self.cleavable
            .clone()
            .or(self.reagent.and_then(Reagent::stubs))
    }

    pub fn is_cleavable(&self) -> bool {
        self.stubs().is_some()
    }

    /// Is the reagent a disulfide bond?
    pub fn is_disulfide(&self) -> bool {
        self.reagent == Some(Reagent::Disulfide)
    }

    /// The residues both ends of a homobifunctional linker react with:
    /// `residues`, or a disulfide's cysteines
    pub fn link_residues(&self) -> &str {
        if self.is_disulfide() {
            "C"
        } else {
            &self.residues
        }
    }

    /// Does a homobifunctional linker take the protein N-terminal amine?
    /// `protein_nterm`, and never for a disulfide
    pub fn links_protein_nterm(&self) -> bool {
        self.protein_nterm && !self.is_disulfide()
    }

    /// [`Self::link_residues`] in Sage's site notation, with `[` when the
    /// linker takes the protein N-terminus
    pub fn link_site_spec(&self) -> String {
        let mut spec = self.link_residues().to_string();
        if self.links_protein_nterm() {
            spec.push('[');
        }
        spec
    }

    /// Are heavy fragments also matched at their isotope peaks
    /// (`fragment_isotopes`; absent, only for disulfides)?
    pub fn matches_fragment_isotopes(&self) -> bool {
        self.fragment_isotopes.unwrap_or(self.is_disulfide())
    }

    /// The forms a disulfide's cysteine may take in a fragment once the bond
    /// broke, besides carrying its partner: with `disulfide_etd`, those ETD
    /// leaves ([`RELEASED_CYSTEINE`]); with `cleaved_disulfide_ions`, those
    /// HCD and CID leave ([`CLEAVED_CYSTEINE`]). Empty for other reagents.
    pub fn cleaved_cysteine_forms(&self) -> Vec<f32> {
        let mut forms: Vec<f32> = Vec::new();
        if !self.is_disulfide() {
            return forms;
        }
        let etd = if self.disulfide_etd { &RELEASED_CYSTEINE[..] } else { &[] };
        let hcd = if self.cleaved_disulfide_ions { &CLEAVED_CYSTEINE[..] } else { &[] };
        for &form in etd.iter().chain(hcd) {
            if !forms.contains(&form) {
                forms.push(form);
            }
        }
        forms
    }

    /// The diagnostic ions: `diagnostic_ions`, or else the reagent's (DSS/BS3
    /// when nothing is set, none for a custom `mass`)
    pub fn linker_ions(&self) -> Vec<LinkerIon> {
        match (&self.diagnostic_ions, self.reagent, self.mass) {
            (Some(list), ..) => list.clone(),
            (None, Some(reagent), _) => reagent.linker_ions(),
            (None, None, None) => Reagent::Dss.linker_ions(),
            (None, None, Some(_)) => Vec::new(),
        }
    }

    /// The m/z of the diagnostic ions at a fixed m/z, in their order: the
    /// spectrum processor's markers ([`crate::spectrum::SpectrumProcessor::with_markers`])
    pub fn marker_mz(&self) -> Vec<f32> {
        self.linker_ions().iter().filter(|i| i.kind == LinkerIonKind::Ion).map(|i| i.mass).take(32).collect()
    }

    pub fn validate(&self) -> Result<(), String> {
        let ions = self.linker_ions();
        if ions.len() > 32 {
            return Err(format!("crosslink.diagnostic_ions: at most 32 ions, got {}", ions.len()));
        }
        for ion in &ions {
            if ion.name.trim().is_empty() {
                return Err("crosslink.diagnostic_ions: every ion needs a name".into());
            }
            let ok = match ion.kind {
                LinkerIonKind::Ion => ion.mass > 0.0,
                LinkerIonKind::Partner => ion.mass > -50.0,
            };
            if !ion.mass.is_finite() || !ok {
                return Err(format!("crosslink.diagnostic_ions: `{}` has no usable mass ({})", ion.name, ion.mass));
            }
            if !ion.bonus.is_finite() {
                return Err(format!("crosslink.diagnostic_ions: `{}` has no usable bonus", ion.name));
            }
        }
        match (self.precursors, self.precursor_lists.is_empty()) {
            (PrecursorSource::File, true) => {
                return Err("crosslink.precursors `file` needs `precursor_lists`: the lists' files or folders".into())
            }
            (PrecursorSource::Instrument | PrecursorSource::Ms1, false) => {
                return Err("crosslink.precursor_lists are read only with `precursors` set to `file`".into())
            }
            _ => {}
        }
        if self.reagent.is_some() && self.mass.is_some() {
            return Err(
                "crosslink: set either `reagent`, or a custom `mass` (+ `cleavable`), not both"
                    .into(),
            );
        }
        if self.disulfide_etd && !self.is_disulfide() {
            return Err("crosslink.disulfide_etd searches disulfides: it needs `reagent` `disulfide`".into());
        }
        if let Some(shift) = self.heavy_linker {
            if !shift.is_finite() || shift <= 0.0 || shift > 50.0 {
                return Err(format!("crosslink.heavy_linker: the heavy form's extra mass in Da, above 0 (got {shift})"));
            }
            if self.is_cleavable() || self.is_disulfide() {
                return Err("crosslink.heavy_linker: isotope-labelled linkers are searched for non-cleavable reagents only".into());
            }
        }
        // `cleavable` may override the stub masses of an MS-cleavable preset
        if self.cleavable.is_some() && self.reagent.is_some_and(|r| r.stubs().is_none()) {
            return Err(
                "crosslink.cleavable can only be combined with an MS-cleavable reagent (dsso, dsbu)"
                    .into(),
            );
        }
        let mass = self.linker_mass();
        // Zero-length reagents (EDC, DMTMM) *remove* a water: -18.010565
        if !mass.is_finite() || mass < -20.0 {
            return Err(format!(
                "crosslink.mass must be positive, or about -18.0106 for a zero-length linker; got {}",
                mass
            ));
        }
        if let Some(stubs) = self.stubs() {
            let arms = stubs.arms();
            for arm in &arms {
                if !(arm.short > 0.0 && arm.long > arm.short) {
                    return Err("crosslink.cleavable requires 0 < short < long (on each arm)".into());
                }
                if arm.alt.iter().any(|&m| !(m > 0.0)) {
                    return Err("crosslink.cleavable.alt masses must be positive".into());
                }
            }
            // a cleavage leaves one arm's short stub and the other arm's long stub
            for (a, b) in stubs.arm_pairs() {
                let sum = arms[a].short + arms[b].long;
                if (sum - mass).abs() > 0.02 {
                    let what = if stubs.other.is_some() {
                        "one arm's short stub + the other arm's long stub"
                    } else {
                        "short + long stubs"
                    };
                    return Err(format!(
                        "crosslink.cleavable: {what} ({sum}) must equal the linker mass ({mass})"
                    ));
                }
            }
        }
        match (&self.site1, &self.site2) {
            (None, None) => {
                if self.residues.is_empty()
                    || !self.residues.bytes().all(|b| b.is_ascii_uppercase())
                {
                    return Err(format!(
                        "crosslink.residues must be uppercase amino acid letters, got `{}`",
                        self.residues
                    ));
                }
            }
            (Some(_), None) | (None, Some(_)) => {
                return Err("crosslink: set both `site1` and `site2`, or neither".into());
            }
            (Some(s1), Some(s2)) => {
                for (key, site) in [("site1", s1), ("site2", s2)] {
                    if site.is_empty()
                        || !site
                            .bytes()
                            .all(|b| b.is_ascii_uppercase() || b == b'[' || b == b']')
                    {
                        return Err(format!(
                            "crosslink.{key} must be uppercase amino acid letters, plus `[` (protein \
                             N-terminus) or `]` (protein C-terminus), got `{site}`"
                        ));
                    }
                }
            }
        }
        if self.candidates == 0 {
            return Err("crosslink.candidates must be at least 1".into());
        }
        if self.linear_proteins && !self.linear_search {
            return Err("crosslink.linear_proteins needs crosslink.linear_search: the linear search finds the proteins".into());
        }
        if !(self.linear_protein_fdr > 0.0 && self.linear_protein_fdr <= 1.0) {
            return Err(format!("crosslink.linear_protein_fdr must be above 0 and at most 1, got {}", self.linear_protein_fdr));
        }
        if self.skip_linear_spectra && !self.linear_search {
            return Err(
                "crosslink.skip_linear_spectra needs crosslink.linear_search: the linear search finds the spectra to skip".into(),
            );
        }
        if !(self.linear_spectrum_fdr > 0.0 && self.linear_spectrum_fdr <= 1.0) {
            return Err(format!("crosslink.linear_spectrum_fdr must be above 0 and at most 1, got {}", self.linear_spectrum_fdr));
        }
        if self.chain_survivors == 0 {
            return Err("crosslink.chain_survivors must be at least 1".into());
        }
        if self.min_chain_peaks == 0 {
            return Err("crosslink.min_chain_peaks must be at least 1".into());
        }
        if let Some(n) = self.multivalent {
            if !(2..=MAX_VALENCY).contains(&n) {
                return Err(format!("crosslink.multivalent must be 2 to {MAX_VALENCY} (linkers per species), got {n}"));
            }
        }
        Ok(())
    }

    /// Carbon and sulfur atoms the linker adds to a crosslinked species, for MS1
    /// isotope envelopes. Custom reagents are estimated from their mass.
    pub fn linker_composition(&self) -> (u16, u16) {
        if let Some(mass) = self.mass {
            return ((mass / 14.0).round().max(0.0) as u16, 0);
        }
        match self.reagent.unwrap_or(Reagent::Dss) {
            Reagent::Dss | Reagent::Bs3 => (8, 0),   // C8H10O2
            Reagent::Dsg | Reagent::Bs2g => (5, 0),  // C5H4O2
            Reagent::Dsso => (6, 1),                 // C6H6O3S
            Reagent::Dsbu => (9, 0),                 // C9H14N2O3
            Reagent::Dsau => (5, 0),                 // C5H4N2O3
            Reagent::Dspu => (7, 0),                 // C7H8N2O3
            Reagent::Edc | Reagent::Dmtmm => (0, 0), // -H2O
            Reagent::Clixlink => (12, 1),            // C12H13NO4S
            Reagent::Phox | Reagent::Tbdspp => (8, 0), // C8H3O5P
            Reagent::Sda => (5, 0),                  // C5H6O
            Reagent::Tg2 => (0, 0),                  // -NH3
            Reagent::Disulfide => (0, 0),            // -H2
        }
    }

    /// The linker's formula (Unimod notation, [`crate::formula`]) for MS1
    /// isotope envelopes; none for a custom mass
    pub fn linker_formula(&self) -> Option<&'static str> {
        if self.mass.is_some() {
            return None;
        }
        Some(match self.reagent.unwrap_or(Reagent::Dss) {
            Reagent::Dss | Reagent::Bs3 => "C(8) H(10) O(2)",
            Reagent::Dsg | Reagent::Bs2g => "C(5) H(4) O(2)",
            Reagent::Dsso => "C(6) H(6) O(3) S",
            Reagent::Dsbu => "C(9) H(12) N(2) O(3)",
            Reagent::Dsau => "C(5) H(4) N(2) O(3)",
            Reagent::Dspu => "C(7) H(8) N(2) O(3)",
            Reagent::Edc | Reagent::Dmtmm => "H(-2) O(-1)",
            Reagent::Clixlink => "C(12) H(13) N O(4) S",
            Reagent::Phox | Reagent::Tbdspp => "C(8) H(3) O(5) P",
            Reagent::Sda => "C(5) H(6) O",
            Reagent::Tg2 => "H(-3) N(-1)",
            Reagent::Disulfide => "H(-2)",
        })
    }

    /// The crosslinker as a ProForma 2.0 modification (without its `#XL`
    /// label): its XLMOD term where ProForma readers such as Annotator know the
    /// term's mass (cleavable ones then also bring their stub forms), otherwise
    /// its formula or mass delta
    /// [`Self::proforma_linker`] of a match's linker form: the heavy form of
    /// an isotope-labelled linker as its mass
    pub fn proforma_linker_for(&self, linker_label: u8) -> String {
        match (linker_label, self.heavy_linker) {
            (1, Some(_)) => format!("{:+}", self.linker_mass_for(1)),
            _ => self.proforma_linker(),
        }
    }

    pub fn proforma_linker(&self) -> String {
        match (self.reagent, self.mass) {
            (Some(Reagent::Dss), _) | (None, None) => "XLMOD:02001".into(),
            (Some(Reagent::Bs3), _) => "XLMOD:02000".into(),
            (Some(Reagent::Dsg), _) => "XLMOD:02006".into(),
            (Some(Reagent::Bs2g), _) => "XLMOD:02005".into(),
            (Some(Reagent::Dsso), _) => "XLMOD:02126".into(),
            (Some(Reagent::Dsbu), _) => "XLMOD:02120".into(),
            (Some(Reagent::Dmtmm), _) => "XLMOD:02208".into(),
            // zero-length amide bond: one water lost
            (Some(Reagent::Edc), _) => "Formula:H-2O-1".into(),
            // XLMOD:02253 carries no mass in Annotator's copy of XLMOD; the
            // exact mass, as f32 would print +267.05652
            (Some(Reagent::Clixlink), _) => "+267.05653".into(),
            // as formulas: Annotator's copy of XLMOD may not have the terms
            (Some(Reagent::Phox | Reagent::Tbdspp), _) => "Formula:C8H3O5P".into(),
            (Some(Reagent::Dsau), _) => "Formula:C5H4N2O3".into(),
            (Some(Reagent::Dspu), _) => "Formula:C7H8N2O3".into(),
            (Some(Reagent::Sda), _) => "Formula:C5H6O".into(),
            // isopeptide bond: one NH3 lost
            (Some(Reagent::Tg2), _) => "Formula:H-3N-1".into(),
            // two hydrogens lost (PSI-MOD's L-cystine cross-link, MOD:00034)
            (Some(Reagent::Disulfide), _) => "Formula:H-2".into(),
            (None, Some(mass)) => format!("{mass:+}"),
        }
    }

    /// The two site specifications of a heterobifunctional reagent, if any
    pub fn hetero_sites(&self) -> Option<(String, String)> {
        match (&self.site1, &self.site2) {
            (Some(s1), Some(s2)) => Some((s1.clone(), s2.clone())),
            _ => self
                .reagent
                .and_then(Reagent::sites)
                .map(|(s1, s2)| (s1.into(), s2.into())),
        }
    }

    /// Does the linear search run on every file before the crosslink search
    /// (`linear_proteins` or `skip_linear_spectra`), each file read twice?
    pub fn linear_first(&self) -> bool {
        self.linear_search && (self.linear_proteins || self.skip_linear_spectra)
    }

    /// Do the two ends of the linker react with different groups?
    pub fn is_heterobifunctional(&self) -> bool {
        self.hetero_sites().is_some()
    }

    /// 0-based residue indices of `peptide` that can carry a crosslink (either
    /// end of the linker, see [`CrosslinkSettings::link_site_roles`]).
    pub fn link_sites(&self, peptide: &Peptide) -> Vec<usize> {
        self.link_site_roles(peptide)
            .into_iter()
            .map(|(site, _)| site)
            .collect()
    }

    /// Link sites of `peptide` with the linker end(s) each can take: a bitmask
    /// of [`SITE1`] and [`SITE2`]. Both bits are set for homobifunctional
    /// reagents. Use [`pairable`] to check two sites against each other.
    ///
    /// A residue is excluded if it is already modified (this also covers
    /// static modifications that block the amine, e.g. TMT), and a peptide's
    /// C-terminal residue is excluded unless it is the protein C-terminus
    /// (see [`CrosslinkSettings::allow_cterm_residue`]).
    pub fn link_site_roles(&self, peptide: &Peptide) -> Vec<(usize, u8)> {
        let Some((site1, site2)) = self.hetero_sites() else {
            let sites = self.sites_of(peptide, self.link_residues().as_bytes(), self.links_protein_nterm(), false);
            return sites.into_iter().map(|s| (s, SITE1 | SITE2)).collect();
        };
        let mut roles = std::collections::BTreeMap::<usize, u8>::new();
        for (spec, role) in [(site1, SITE1), (site2, SITE2)] {
            let residues = spec.bytes().filter(u8::is_ascii_uppercase).collect::<Vec<_>>();
            let sites = self.sites_of(peptide, &residues, spec.contains('['), spec.contains(']'));
            for site in sites {
                *roles.entry(site).or_default() |= role;
            }
        }
        roles.into_iter().collect()
    }

    /// Sites reacting with one group: `residues`, optionally the protein
    /// N-terminal amine and the protein C-terminal carboxyl
    fn sites_of(&self, peptide: &Peptide, residues: &[u8], nterm: bool, cterm: bool) -> Vec<usize> {
        let n = peptide.sequence.len();
        let mut sites = Vec::new();
        for (i, aa) in peptide.sequence.iter().enumerate() {
            // a modified residue is blocked; a SILAC label is only isotopes
            let blocked = peptide.modifications[i].is_some_and(|m| !self.labels.contains(&m));
            if !residues.contains(aa) || blocked {
                continue;
            }
            // a disulfide blocks no protease: a cysteine ends a peptide only
            // where the enzyme rules let a cleavage follow it
            if i + 1 == n
                && !self.allow_cterm_residue
                && !self.is_disulfide()
                && !matches!(peptide.position, Position::Cterm | Position::Full)
            {
                continue;
            }
            sites.push(i);
        }
        // The protein N-terminal amine reacts like a residue-0 site: every b-ion
        // contains it, so it shares residue 0's fragment-ion model.
        if nterm
            && matches!(peptide.position, Position::Nterm | Position::Full)
            && peptide.nterm.is_none()
            && !sites.contains(&0)
        {
            sites.insert(0, 0);
        }
        // Likewise the protein C-terminal carboxyl and the last residue: every
        // y-ion contains it
        if cterm
            && n > 0
            && matches!(peptide.position, Position::Cterm | Position::Full)
            && peptide.cterm.is_none()
            && !sites.contains(&(n - 1))
        {
            sites.push(n - 1);
        }
        sites
    }
}

#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum LinkKind {
    /// Two peptides joined by the linker
    #[default]
    Inter,
    /// One peptide linked to itself
    Loop,
    /// Multivalent: two or more linkers holding peptides together (several
    /// links between two peptides, or three or more peptides); see [`Species`]
    Multi,
}

/// A multivalent crosslinked species: peptides (copies of one peptide count
/// separately) and the links between them
#[derive(Clone, Debug, Default, PartialEq, Serialize)]
pub struct Species {
    pub peptides: Vec<PeptideIx>,
    /// `(peptide, site, peptide, site)`: indices into `peptides` and 0-based
    /// link residues
    pub links: Vec<(u8, u16, u8, u16)>,
    /// Matched fragment ions per peptide, and those carrying a linker
    pub matched: Vec<u16>,
    /// Each peptide's own score (as `alpha_score` / `beta_score` of a pair)
    pub scores: Vec<f64>,
    pub linked: Vec<u16>,
    /// Decoy peptides in the species
    pub decoys: u8,
    /// MS-cleavable linkers: peaks of parts of the species freed by breaking a
    /// single linker (`b1c` + stub from `a1b1c`), the evidence for which
    /// peptides are linked to which; 0 otherwise
    pub topology_peaks: u16,
}

impl Species {
    /// Topology in letters: distinct peptides `a`, `b`, … in order, links as
    /// their count: `a2b`, `a1b1c`, `a1a1b`; a branched species lists its
    /// edges, `a1b,b1c,b1d`
    pub fn topology(&self) -> String {
        let mut letters: Vec<PeptideIx> = Vec::new();
        let letter = |ix: PeptideIx, letters: &mut Vec<PeptideIx>| {
            let i = letters.iter().position(|&l| l == ix).unwrap_or_else(|| {
                letters.push(ix);
                letters.len() - 1
            });
            (b'a' + i as u8) as char
        };
        let n = self.peptides.len();
        // edge multiplicities between nodes
        let mut count: Vec<((u8, u8), usize)> = Vec::new();
        for &(a, _, b, _) in &self.links {
            let key = (a.min(b), a.max(b));
            match count.iter_mut().find(|(k, _)| *k == key) {
                Some((_, c)) => *c += 1,
                None => count.push((key, 1)),
            }
        }
        count.sort();
        let degree = |v: u8| count.iter().filter(|((a, b), _)| *a == v || *b == v).count();
        // a chain: every peptide meets at most two others; walk it from an end
        let is_chain = (0..n as u8).all(|v| degree(v) <= 2) && count.len() + 1 == n;
        if is_chain {
            let start = (0..n as u8).find(|&v| degree(v) <= 1).unwrap_or(0);
            let mut out = String::new();
            let (mut prev, mut cur) = (u8::MAX, start);
            for _ in 0..n {
                out.push(letter(self.peptides[cur as usize], &mut letters));
                let next = count
                    .iter()
                    .find(|((a, b), _)| (*a == cur && *b != prev) || (*b == cur && *a != prev));
                let Some(&((a, b), k)) = next else { break };
                out.push_str(&k.to_string());
                prev = cur;
                cur = if a == cur { b } else { a };
            }
            return out;
        }
        let parts: Vec<String> = count
            .iter()
            .map(|&((a, b), k)| {
                let la = letter(self.peptides[a as usize], &mut letters);
                let lb = letter(self.peptides[b as usize], &mut letters);
                format!("{la}{k}{lb}")
            })
            .collect();
        parts.join(",")
    }
}

/// Target/decoy composition of a match. For loop-links (one peptide) the class
/// is `TT` for a target peptide and `DD` for a decoy.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub enum PairClass {
    #[default]
    TT,
    TD,
    DD,
}

impl PairClass {
    fn of(a_decoy: bool, b_decoy: bool) -> Self {
        match (a_decoy, b_decoy) {
            (false, false) => PairClass::TT,
            (true, true) => PairClass::DD,
            _ => PairClass::TD,
        }
    }
}

/// How the residues of a pair's two peptides relate, with I and L alike and
/// modifications set aside
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub enum Overlap {
    /// Neither sequence lies inside the other (and loop-links and
    /// multivalent species)
    #[default]
    Distinct,
    /// One peptide's sequence lies inside the other's, as when they are a
    /// missed cleavage apart. The two share fragments like copies of one
    /// peptide, but a decoy pair seldom nests, so the decoys cannot tell how
    /// many such pairs are false
    Nested,
    /// One sequence twice: copies of one peptide, modified alike or not.
    /// Such pairs have an FDR group of their own (see [`fdr_group`])
    Identical,
}

impl Overlap {
    /// Of two peptides' residues
    pub fn of(a: &[u8], b: &[u8]) -> Self {
        let same = |x: &u8, y: &u8| x == y || (matches!(x, b'I' | b'L') && matches!(y, b'I' | b'L'));
        let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
        let is_short = |w: &[u8]| w.iter().zip(short).all(|(x, y)| same(x, y));
        if short.len() == long.len() && is_short(long) {
            Overlap::Identical
        } else if !short.is_empty() && long.windows(short.len()).any(is_short) {
            Overlap::Nested
        } else {
            Overlap::Distinct
        }
    }
}

/// A crosslink-spectrum match (CSM)
#[derive(Clone, Debug, Default, Serialize)]
pub struct CrosslinkMatch {
    pub psm_id: usize,
    pub spec_id: String,
    pub file_id: usize,
    pub rank: u32,
    pub kind: LinkKind,
    pub class: PairClass,
    /// Better-supported peptide of the pair
    pub alpha: PeptideIx,
    /// `None` for loop-links
    pub beta: Option<PeptideIx>,
    /// 0-based link residue on `alpha`
    pub alpha_site: u16,
    /// 0-based link residue on `beta`; for loop-links, the second link residue on `alpha`
    pub beta_site: u16,
    /// Do the two peptides share a protein? (always true for loop-links)
    pub intra_protein: bool,
    /// Pairs: is one peptide's sequence the other's, or inside it? Set for
    /// the matches a spectrum keeps
    pub overlap: Overlap,
    pub charge: u8,
    /// Which of its spectrum's precursors the match explains: 0 the
    /// instrument's, 1 and up those found in its MS1 scans or listed for it
    /// (`precursors`)
    pub precursor: u8,
    /// The m/z the spectrum's file records for its precursor (the
    /// instrument's, precursor 0), whichever precursor the match was made
    /// against: for one found in the MS1 scans, `expmass` is that one's. NaN
    /// when the spectrum has none
    pub instrument_mz: f32,
    pub rt: f32,
    pub expmass: f32,
    pub calcmass: f32,
    pub precursor_ppm: f32,
    pub isotope_error: f32,
    /// Joint hyperscore over both chains
    pub hyperscore: f64,
    pub alpha_score: f64,
    pub beta_score: f64,
    pub alpha_matched: u16,
    pub beta_matched: u16,
    /// Non-cleavable linkers: matched ions carrying the linker, per chain
    /// (loop-links: `alpha_linked` only). Cleavable loop-links: matched
    /// stub-carrying ions inside the opened ring.
    pub alpha_linked: u16,
    pub beta_linked: u16,
    pub delta_next: f64,
    /// Number of candidate pairs scored for this spectrum
    pub pairs_scored: u32,
    /// MS-cleavable linkers: number of stub-peptide (doublet) peaks supporting
    /// the pair: 2 of the peptide the doublet was found for, and up to 3 of
    /// its partner (short, long and alternative stub). Disulfides searched
    /// for ETD (`disulfide_etd`): its peptides seen released, 1 or 2.
    pub stub_peaks: u8,
    /// The crosslinker's diagnostic ions found in the spectrum: bit `i` for
    /// the `i`-th of [`CrosslinkSettings::linker_ions`]. Set for the matches
    /// a spectrum keeps.
    pub diagnostic: u32,
    /// Added to [`rank_score`] for them (`diagnostic_scoring`): the sum of
    /// the found ions' `bonus`
    pub diagnostic_bonus: f32,
    /// Pairs: how many partner peptides of `alpha` the spectrum's candidates
    /// hold, this match's own included (0: not a pair). Like the other
    /// `partner_` fields, set for the matches a spectrum keeps, from every
    /// candidate pair scored for it (any precursor hypothesis, either chain
    /// order), before the cut to `report_psms`. The margin counts in the FDR
    /// only through `partner_bonus`.
    pub partners: u32,
    /// Pairs: `beta_score` minus the best chain score of another partner of
    /// `alpha` among those candidates; NaN when there is none. A wrong
    /// partner of a right peptide (most false matches in a large search)
    /// seldom leads the others by much.
    pub partner_margin: f32,
    /// Pairs: mean of the other partners' chain scores (each partner's
    /// best); NaN when there is none
    pub partner_mean: f32,
    /// Pairs: their standard deviation; NaN with fewer than two
    pub partner_sd: f32,
    /// MS-cleavable pairs: the share of the spectrum's peak intensity in the
    /// stub-peptide peaks of both peptides (0 to 1); disulfide pairs searched
    /// for ETD, in their released peptides; NaN for other matches. Reported,
    /// not scored.
    pub stub_intensity: f32,
    /// Pairs: what the partner's evidence ([`partner_terms`]) adds to
    /// [`rank_score`]. Set by the FDR when it ranks the pairs by it
    /// ([`PairScore::Partner`]), 0 otherwise.
    pub partner_bonus: f32,
    /// Pairs: the residues of both peptides as the retention-time model
    /// counts them ([`rt_composition`]); zeros for other matches
    pub composition: [u8; RT_COUNTS],
    /// Pairs: the retention time a model learned from the run's confident
    /// pairs predicts for this pair from its residues
    /// ([`retention_time_check`]), in the units of `rt`; NaN without a model
    pub rt_predicted: f32,
    /// Pairs: `rt` minus `rt_predicted`, in robust standard deviations of the
    /// model's confident pairs; NaN without a model. A match more than
    /// [`RT_OUTLIER_SIGMAS`] off keeps its row with q = 1.
    pub rt_error: f32,
    /// The precursor's charge was not recorded: this is the best of the
    /// charges tried (`precursor_charge`). Such matches get their FDR among
    /// themselves
    #[serde(skip)]
    pub charge_guessed: bool,
    /// Precursor inverse ion mobility (0 if the instrument doesn't report one)
    pub ims: f32,
    /// The precursor's peak along 1/K0, where it was measured (timsTOF
    /// DDA-PASEF)
    pub ims_peak: Option<crate::spectrum::MobilityPeak>,
    /// q-value of the match itself (CSM level)
    pub spectrum_q: f32,
    /// q-value of its crosslink: the unique peptide pair + sites, scored by
    /// its best match (see [`assign_q_values`])
    pub crosslink_q: f32,
    /// Multivalent species (`kind == Multi`): every peptide and link. `alpha`
    /// / `beta` and their sites are then the species' first link.
    pub species: Option<Box<Species>>,
    /// Matched fragment ions of pairs and loop-links, when the search keeps
    /// them (spectral libraries; see [`CrosslinkScorer::annotate`])
    #[serde(skip)]
    pub fragments: Option<Box<Vec<LinkedFragment>>>,
    /// Isotope-labelled linker (`heavy_linker`): the form the match was made
    /// with, 0 light, 1 heavy (always 0 without one)
    pub linker_label: u8,
}

impl CrosslinkMatch {
    /// Accepted at FDR `level`: target-target, with both the match's own
    /// q-value and its crosslink's at or below `level`. The CSM q-value alone
    /// does not control the crosslinks: false matches spread over many
    /// crosslinks of one match each, true ones gather on fewer, so unique
    /// crosslinks counted from matches at 1% CSM FDR can be several times over
    /// 1% false. Both together give matches at 1% whose crosslinks are at 1%.
    pub fn accepted(&self, level: f32) -> bool {
        self.class == PairClass::TT && self.spectrum_q <= level && self.crosslink_q <= level
    }
}

/// A matched fragment ion of a crosslink-spectrum match
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LinkedFragment {
    /// 0: alpha, 1: beta
    pub peptide: u8,
    pub kind: Kind,
    /// Series number: residues the ion contains
    pub number: u16,
    pub charge: u8,
    /// Calculated m/z
    pub mz: f32,
    /// Intensity of the matched peak
    pub intensity: f32,
    /// Carries the linker: with the partner peptide, or one of an MS-cleavable
    /// linker's stubs
    pub linked: bool,
    /// Neutral mass added to the plain backbone ion
    pub shift: f32,
}

static CSM_COUNTER: AtomicUsize = AtomicUsize::new(1);

/// Matched-fragment tally, same quantities that feed Sage's hyperscore
#[derive(Copy, Clone, Default, Debug)]
struct Tally {
    b: u16,
    y: u16,
    sum_b: f32,
    sum_y: f32,
}

impl Tally {
    fn matched(&self) -> u16 {
        self.b + self.y
    }

    fn combine(&self, other: &Tally) -> Tally {
        Tally {
            b: self.b + other.b,
            y: self.y + other.y,
            sum_b: self.sum_b + other.sum_b,
            sum_y: self.sum_y + other.sum_y,
        }
    }

    fn score(&self, score_type: ScoreType) -> f64 {
        score_type.score(self.b, self.y, self.sum_b, self.sum_y)
    }
}

/// How a chain is attached to the rest of the crosslinked species
#[derive(Copy, Clone, Debug)]
pub enum Link {
    /// Linked at residue `site` to another chain; ions containing `site` carry `shift`
    /// (= mass of the other chain + linker)
    Single { site: usize, shift: f32 },
    /// Loop-link between residues `first < second` of the same chain
    Loop {
        first: usize,
        second: usize,
        shift: f32,
    },
}

/// Theoretical (neutral) fragment ions of one chain of a crosslinked species.
///
/// Ion `idx` of an N-terminal series (a/b/c) contains residues `0..=idx`; ion
/// `idx` of a C-terminal series (x/y/z) contains residues `idx+1..`.
pub fn chain_ions(
    peptide: &Peptide,
    mods: &Modifications,
    kinds: &[Kind],
    link: Link,
) -> Vec<(Kind, f32)> {
    let mut ions = Vec::with_capacity(kinds.len() * peptide.sequence.len());
    for &kind in kinds {
        let n_terminal = matches!(kind, Kind::A | Kind::B | Kind::C);
        let contains = |site: usize, idx: usize| {
            if n_terminal {
                idx >= site
            } else {
                idx < site
            }
        };
        for (idx, ion) in IonSeries::new(peptide, kind, mods).enumerate() {
            let mass = match link {
                Link::Single { site, shift } => {
                    ion.monoisotopic_mass + if contains(site, idx) { shift } else { 0.0 }
                }
                Link::Loop {
                    first,
                    second,
                    shift,
                } => match (contains(first, idx), contains(second, idx)) {
                    (false, false) => ion.monoisotopic_mass,
                    (true, true) => ion.monoisotopic_mass + shift,
                    // Cleaving inside the ring doesn't separate fragments
                    _ => continue,
                },
            };
            ions.push((kind, mass));
        }
    }
    ions
}

/// The ions of [`chain_ions`] that carry the link's `shift`: the ones that
/// contain the link site (loop-links: both sites)
pub fn linked_ions(peptide: &Peptide, mods: &Modifications, kinds: &[Kind], link: Link) -> Vec<(Kind, f32)> {
    let unshifted = match link {
        Link::Single { site, .. } => Link::Single { site, shift: 0.0 },
        Link::Loop { first, second, .. } => Link::Loop { first, second, shift: 0.0 },
    };
    chain_ions(peptide, mods, kinds, link)
        .into_iter()
        .zip(chain_ions(peptide, mods, kinds, unshifted))
        .filter(|(shifted, plain)| shifted.1 != plain.1)
        .map(|(ion, _)| ion)
        .collect()
}

/// Theoretical (neutral) fragment ions of a loop-link of an MS-cleavable
/// linker whose ring opened in the collision cell: `(all ions, ring ions)`.
///
/// Residue `first < second` carry the arms `at_first` / `at_second`. Once the
/// linker is cleaved, a backbone cleavage *inside* the ring separates
/// fragments too: those contain one linked residue and carry one of its arm's
/// stubs (any of short, long, alt). These ring ions are the evidence of the
/// loop-link and are returned separately as well. Ions containing both
/// residues carry both stubs, one arm's short stub and the other arm's long
/// (= the linker mass) or alt stub, or the intact linker; ions containing
/// neither are ordinary linear ions.
#[allow(clippy::too_many_arguments)]
pub fn cleaved_loop_ions(
    peptide: &Peptide,
    mods: &Modifications,
    kinds: &[Kind],
    first: usize,
    second: usize,
    at_first: &ArmStubs,
    at_second: &ArmStubs,
    linker: f32,
) -> (Vec<(Kind, f32)>, Vec<(Kind, f32)>) {
    // stubs summed over both sites: exactly one of them the short stub
    let mut both = vec![linker];
    for (x, y) in [(at_first, at_second), (at_second, at_first)] {
        for long in std::iter::once(y.long).chain(y.alt.iter().copied()) {
            let sum = x.short + long;
            if both.iter().all(|b| (b - sum).abs() > 1e-3) {
                both.push(sum);
            }
        }
    }
    let (mut all, mut ring) = (Vec::new(), Vec::new());
    for &kind in kinds {
        let n_terminal = matches!(kind, Kind::A | Kind::B | Kind::C);
        let contains = |site: usize, idx: usize| if n_terminal { idx >= site } else { idx < site };
        for (idx, ion) in IonSeries::new(peptide, kind, mods).enumerate() {
            let mass = ion.monoisotopic_mass;
            match (contains(first, idx), contains(second, idx)) {
                (false, false) => all.push((kind, mass)),
                (true, true) => all.extend(both.iter().map(|s| (kind, mass + s))),
                (true, false) => ring.extend(at_first.all().into_iter().map(|s| (kind, mass + s))),
                (false, true) => ring.extend(at_second.all().into_iter().map(|s| (kind, mass + s))),
            }
        }
    }
    all.extend(ring.iter().copied());
    (all, ring)
}

/// Theoretical (neutral) ions of `peptide` that hold residue `site`, once
/// with each of `forms` added: a disulfide's fragments whose cysteine lost its
/// partner when the bond broke (pb and py ions, see
/// [`CrosslinkSettings::cleaved_cysteine_forms`])
pub fn site_form_ions(peptide: &Peptide, mods: &Modifications, kinds: &[Kind], site: usize, forms: &[f32]) -> Vec<(Kind, f32)> {
    let mut ions = Vec::new();
    for &kind in kinds {
        let n_terminal = matches!(kind, Kind::A | Kind::B | Kind::C);
        for (idx, ion) in IonSeries::new(peptide, kind, mods).enumerate() {
            let holds = if n_terminal { idx >= site } else { idx < site };
            if holds {
                ions.extend(forms.iter().map(|form| (kind, ion.monoisotopic_mass + form)));
            }
        }
    }
    ions
}

/// Theoretical (neutral) ions of a disulfide loop-link whose bond broke,
/// between cysteines `first < second`, besides those [`chain_ions`] gives
/// the intact ring: a backbone cleavage inside the opened ring separates
/// fragments, which hold one cysteine in one of `forms`; and fragments
/// holding both cysteines carry each of `both` (an ETD-opened ring: the
/// thiol and the thiyl radical, a hydrogen more than the bond).
pub fn opened_ring_ions(
    peptide: &Peptide,
    mods: &Modifications,
    kinds: &[Kind],
    first: usize,
    second: usize,
    forms: &[f32],
    both: &[f32],
) -> Vec<(Kind, f32)> {
    let mut ions = Vec::new();
    for &kind in kinds {
        let n_terminal = matches!(kind, Kind::A | Kind::B | Kind::C);
        let holds = |site: usize, idx: usize| if n_terminal { idx >= site } else { idx < site };
        for (idx, ion) in IonSeries::new(peptide, kind, mods).enumerate() {
            let shifts = match (holds(first, idx), holds(second, idx)) {
                (false, false) => continue,
                (true, true) => both,
                _ => forms,
            };
            ions.extend(shifts.iter().map(|s| (kind, ion.monoisotopic_mass + s)));
        }
    }
    ions
}

fn frag_charge_bound(max_fragment_charge: Option<u8>, precursor_charge: u8) -> u8 {
    // Same rule as the linear search in `scoring.rs`
    precursor_charge
        .min(max_fragment_charge.map(|c| c + 1).unwrap_or(precursor_charge))
        .max(2)
}

/// Expected +1 Da isotopes per Da of a fragment (averagine; see
/// [`crate::precursor_finder::averagine`])
const ISOTOPES_PER_DA: f32 = 5.4138e-4;

/// The isotope peaks a heavy fragment of neutral `mass` is also matched at
/// (`fragment_isotopes`): those of its averagine envelope up to its most
/// intense, at most 5. The envelope's +1 isotopes are a Poisson count of
/// mean `5.4138e-4 x mass`, whose mode is the mean rounded down; up to the
/// mean rounded: none below 924 Da, one to 2,770, two to 4,617, three to
/// 6,465.
pub fn fragment_isotope_steps(mass: f32) -> usize {
    ((mass * ISOTOPES_PER_DA).round().max(0.0) as usize).min(5)
}

/// The most intense peak of an ion of neutral `mass` at `charge`, and which
/// isotope peak it is (0: the monoisotopic): at its monoisotopic m/z, and
/// with `isotopes` at those of its first [`fragment_isotope_steps`] isotope
/// peaks too
fn ion_peak(query: &ProcessedSpectrum, mass: f32, charge: u8, tolerance: Tolerance, isotopes: bool) -> Option<(usize, usize)> {
    let steps = if isotopes { fragment_isotope_steps(mass) } else { 0 };
    (0..=steps)
        .filter_map(|k| {
            let mz = (mass + k as f32 * NEUTRON) / charge as f32;
            select_most_intense_peak(&query.masses, &query.intensities, mz, tolerance, None).map(|i| (i, k))
        })
        .max_by(|a, b| query.intensities[a.0].total_cmp(&query.intensities[b.0]))
}

fn match_ions(
    query: &ProcessedSpectrum,
    ions: &[(Kind, f32)],
    max_fragment_charge: u8,
    tolerance: Tolerance,
    isotopes: bool,
) -> Tally {
    let mut tally = Tally::default();
    for &(kind, mass) in ions {
        for charge in 1..max_fragment_charge {
            if let Some((idx, _)) = ion_peak(query, mass, charge, tolerance, isotopes) {
                let intensity = query.intensities[idx];
                match kind {
                    Kind::A | Kind::B | Kind::C => {
                        tally.b += 1;
                        tally.sum_b += intensity;
                    }
                    _ => {
                        tally.y += 1;
                        tally.sum_y += intensity;
                    }
                }
            }
        }
    }
    tally
}

struct PairEval {
    score: f64,
    site_a: usize,
    site_b: usize,
    tally_a: Tally,
    tally_b: Tally,
}

/// Spectra per chain-kernel call of [`CrosslinkScorer::score_many`] (their
/// hypotheses are the kernel's queries)
const SPECTRA_PER_KERNEL_CALL: usize = 2048;

/// A precursor hypothesis of the chain-reflection search
struct Hypothesis {
    /// which of the spectrum's precursors (see [`CrosslinkMatch::precursor`])
    precursor: u8,
    charge: u8,
    /// the precursor's neutral mass at this charge
    mass: f32,
    iso: i8,
    /// the precursor tolerance's window around `mass` less the isotope error
    lo: f32,
    hi: f32,
    max_fc: u8,
    params: KernelParams,
}

/// The precursor's ion mobility, and its peak along 1/K0, on each match
fn with_ims(query: &ProcessedSpectrum, mut found: Vec<CrosslinkMatch>) -> Vec<CrosslinkMatch> {
    let precursor = query.precursors.first();
    let ims = precursor.and_then(|p| p.inverse_ion_mobility).unwrap_or_default();
    let peak = precursor.and_then(|p| p.mobility_peak);
    for m in &mut found {
        m.ims = ims;
        m.ims_peak = peak;
    }
    found
}

/// Searches spectra for crosslinked peptides. Wraps a linear [`Scorer`] and
/// reuses its tolerances, charge/isotope settings, ion types and score type.
pub struct CrosslinkScorer<'a, 'db> {
    pub scorer: &'a Scorer<'db>,
    pub settings: &'a CrosslinkSettings,
    /// Chain-scoring kernel for the `reflect`/`gpu` backends (non-cleavable only)
    pub kernel: Option<&'a dyn ChainKernel>,
    /// The linker ends where an amine wins a tie of scores (`favor_lysine`)
    pub(crate) amine_favor: AmineFavor,
    /// The crosslinker's diagnostic ions ([`CrosslinkSettings::linker_ions`])
    linker_ions: Vec<LinkerIon>,
    /// A disulfide's cysteine in fragments once the bond broke
    /// ([`CrosslinkSettings::cleaved_cysteine_forms`]); empty otherwise
    cleaved: Vec<f32>,
    /// What fragments holding both cysteines of an opened disulfide
    /// loop-link carry besides the bond's own mass: ETD's thiol and thiyl
    /// radical (`disulfide_etd`)
    ring_both: Vec<f32>,
    /// Disulfides: which peptides have a cysteine that can link, by
    /// database index. Only these take part in the seed search: most
    /// peptides have no cysteine, and would take the seats of those that do.
    linkable: Option<Vec<bool>>,
    /// Match heavy fragments at their isotope peaks too
    /// ([`CrosslinkSettings::matches_fragment_isotopes`])
    fragment_isotopes: bool,
}

impl<'a, 'db> CrosslinkScorer<'a, 'db> {
    pub fn new(scorer: &'a Scorer<'db>, settings: &'a CrosslinkSettings) -> Self {
        let etd = settings.is_disulfide() && settings.disulfide_etd;
        Self {
            scorer,
            settings,
            kernel: None,
            amine_favor: AmineFavor::of(settings),
            linker_ions: settings.linker_ions().into_iter().take(32).collect(),
            cleaved: settings.cleaved_cysteine_forms(),
            ring_both: if etd { vec![RELEASED_CYSTEINE[0] + RELEASED_CYSTEINE[1]] } else { Vec::new() },
            linkable: settings
                .is_disulfide()
                .then(|| scorer.db.peptides.par_iter().map(|p| !settings.link_sites(p).is_empty()).collect()),
            fragment_isotopes: settings.matches_fragment_isotopes(),
        }
    }

    /// The matched fragments of chain `p`, linked at `site` to a partner
    /// `partner` Da heavy: those of [`chain_ions`] (heavy ones at their
    /// isotope peaks too, with `fragment_isotopes`), and for a disulfide the
    /// fragments whose cysteine lost the partner ([`site_form_ions`]). These
    /// are fragments of one peptide, light, and are matched at their
    /// monoisotopic peak: their isotope peaks only add chance matches.
    fn pair_chain_tally(&self, query: &ProcessedSpectrum, p: &Peptide, site: usize, partner: f32, max_fc: u8) -> Tally {
        let db = self.scorer.db;
        let tol = self.scorer.fragment_tol;
        let shift = partner + self.settings.linker_mass();
        let ions = chain_ions(p, &db.modifications, &db.ion_kinds, Link::Single { site, shift });
        let tally = match_ions(query, &ions, max_fc, tol, self.fragment_isotopes);
        if self.cleaved.is_empty() {
            return tally;
        }
        let cleaved = site_form_ions(p, &db.modifications, &db.ion_kinds, site, &self.cleaved);
        tally.combine(&match_ions(query, &cleaved, max_fc, tol, false))
    }

    /// The fragments of a disulfide loop-link that only an opened ring gives
    /// ([`opened_ring_ions`]); empty for other reagents
    fn ring_ions(&self, p: &Peptide, first: usize, second: usize) -> Vec<(Kind, f32)> {
        if self.cleaved.is_empty() && self.ring_both.is_empty() {
            return Vec::new();
        }
        let db = self.scorer.db;
        opened_ring_ions(p, &db.modifications, &db.ion_kinds, first, second, &self.cleaved, &self.ring_both)
    }

    /// [`CrosslinkMatch::stub_intensity`]: of an MS-cleavable pair, the share
    /// of the spectrum's peak intensity in the peaks of either peptide with
    /// any stub of the linker's arms, at charges 1 to the precursor's minus one
    /// (the stub-peptide ions are charge-reduced precursors, found as the
    /// search finds the doublets); of a disulfide pair searched for ETD
    /// (`disulfide_etd`), in its two released peptides, each with a thiol or
    /// a thiyl radical. Each peak counts once. NaN for other matches.
    pub fn stub_intensity(&self, query: &ProcessedSpectrum, m: &CrosslinkMatch) -> f32 {
        let (LinkKind::Inter, Some(beta)) = (m.kind, m.beta) else {
            return f32::NAN;
        };
        // what each peptide carries once the linker broke: an MS-cleavable
        // linker's stubs, or what ETD leaves on a disulfide's cysteines
        let forms: Vec<f32> = match self.settings.stubs() {
            Some(stubs) => stubs.arms().iter().flat_map(ArmStubs::all).collect(),
            None if self.settings.is_disulfide() && self.settings.disulfide_etd => RELEASED_CYSTEINE.to_vec(),
            None => return f32::NAN,
        };
        let total: f32 = query.intensities.iter().sum();
        if total <= 0.0 {
            return f32::NAN;
        }
        let db = self.scorer.db;
        let windows: Vec<(f32, f32)> = [m.alpha, beta]
            .iter()
            .flat_map(|&p| {
                let mass = db[p].monoisotopic;
                forms.iter().map(move |s| mass + s)
            })
            // a heavy peptide's isotope peaks too (`fragment_isotopes`)
            .flat_map(|stubbed| {
                let steps = if self.fragment_isotopes { fragment_isotope_steps(stubbed) } else { 0 };
                (0..=steps).map(move |k| stubbed + k as f32 * NEUTRON)
            })
            .map(|stubbed| self.scorer.fragment_tol.bounds(stubbed))
            .collect();
        let near = |neutral: f32| windows.iter().any(|&(lo, hi)| neutral >= lo && neutral <= hi);
        let max_charge = m.charge.saturating_sub(1).max(1);
        let mut stubbed = 0.0f32;
        for (idx, (&mass, &intensity)) in query.masses.iter().zip(&query.intensities).enumerate() {
            // deisotoped peaks with a charge hold a neutral mass; the others are on a z=1 scale
            let hit = match query.charges.get(idx).copied().unwrap_or(1) {
                z if z > 1 => near(mass),
                _ => (1..=max_charge).any(|z| near(mass * z as f32)),
            };
            if hit {
                stubbed += intensity;
            }
        }
        stubbed / total
    }

    /// The diagnostic ions of match `m` in `query`: bit `i` for the `i`-th of
    /// [`CrosslinkSettings::linker_ions`]. Ions at a fixed m/z come from the
    /// raw peaks ([`ProcessedSpectrum::markers`], looked up before the
    /// top-N cut); the peaks of the pair (the other peptide plus a mass, for
    /// each of the two peptides) from the processed ones, at charges 1 to the
    /// precursor's minus one. Loop-links and multivalent species: the fixed
    /// ions only.
    pub fn diagnostic_ions(&self, query: &ProcessedSpectrum, m: &CrosslinkMatch) -> u32 {
        let db = self.scorer.db;
        let max_fc = frag_charge_bound(self.scorer.max_fragment_charge, m.charge);
        let others: Vec<f32> = match (m.kind, m.beta) {
            (LinkKind::Inter, Some(beta)) => vec![db[beta].monoisotopic, db[m.alpha].monoisotopic],
            _ => Vec::new(),
        };
        let mut bits = 0u32;
        let mut marker = 0;
        for (i, ion) in self.linker_ions.iter().enumerate() {
            let found = match ion.kind {
                LinkerIonKind::Ion => {
                    marker += 1;
                    query.markers & (1 << (marker - 1)) != 0
                }
                LinkerIonKind::Partner => others.iter().any(|&other| {
                    (1..max_fc).any(|z| {
                        ion_peak(query, other + ion.mass, z, self.scorer.fragment_tol, self.fragment_isotopes).is_some()
                    })
                }),
            };
            if found {
                bits |= 1 << i;
            }
        }
        bits
    }

    /// Use the data-parallel reflection algorithm with this chain kernel
    pub fn with_kernel(mut self, kernel: Option<&'a dyn ChainKernel>) -> Self {
        self.kernel = kernel;
        self
    }

    /// Stage 1: linear peptides that explain the most peaks, over every peptide
    /// light enough to be one half of the pair
    fn seeds(
        &self,
        query: &ProcessedSpectrum,
        max_mass: f32,
        max_fragment_charge: u8,
    ) -> Vec<PeptideIx> {
        let db = self.scorer.db;
        let candidates = db.query(
            max_mass,
            Tolerance::Da(-max_mass, 0.0),
            self.scorer.fragment_tol,
        );
        let potential = candidates.pre_idx_hi.saturating_sub(candidates.pre_idx_lo) + 1;
        let mut counts = vec![0u16; potential];

        for &peak in query.masses.iter() {
            for charge in 1..max_fragment_charge {
                for frag in candidates.page_search(peak * charge as f32) {
                    let idx = frag.peptide_index.0 as usize - candidates.pre_idx_lo;
                    counts[idx] = counts[idx].saturating_add(1);
                }
            }
        }

        let linkable = |ix: u32| self.linkable.as_ref().is_none_or(|l| l[ix as usize]);
        let mut hits = counts
            .iter()
            .enumerate()
            .filter(|(_, &c)| c >= MIN_SEED_PEAKS)
            .map(|(i, &c)| (c, (i + candidates.pre_idx_lo) as u32))
            .filter(|&(_, ix)| linkable(ix))
            .collect::<Vec<_>>();

        let k = self.settings.candidates.min(hits.len());
        if k == 0 {
            return Vec::new();
        }
        if k < hits.len() {
            hits.select_nth_unstable_by(k - 1, |a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
            hits.truncate(k);
        }
        // best first (the multivalent search takes the first few)
        hits.sort_unstable_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)));
        hits.into_iter().map(|(_, ix)| PeptideIx(ix)).collect()
    }

    /// Best site combination for a peptide pair.
    ///
    /// The chain tally at a given site doesn't depend on where the *other*
    /// chain is linked, so tallies are computed once per site and combined.
    fn score_pair(
        &self,
        query: &ProcessedSpectrum,
        a: &Peptide,
        b: &Peptide,
        sites_a: &[(usize, u8)],
        sites_b: &[(usize, u8)],
        max_fragment_charge: u8,
    ) -> Option<PairEval> {
        let min_peaks = self.settings.min_chain_peaks;

        let tallies = |p: &Peptide, other: &Peptide, sites: &[(usize, u8)]| {
            sites
                .iter()
                .map(|&(site, roles)| {
                    (site, roles, self.pair_chain_tally(query, p, site, other.monoisotopic, max_fragment_charge))
                })
                .filter(|(_, _, t)| t.matched() >= min_peaks)
                .collect::<Vec<_>>()
        };

        let ta = tallies(a, b, sites_a);
        let tb = tallies(b, a, sites_b);

        // on equal scores, the combination with more amine ends (`favor_lysine`)
        let favor = self.amine_favor;
        let mut best: Option<(u8, PairEval)> = None;
        for &(site_a, roles_a, tally_a) in &ta {
            for &(site_b, roles_b, tally_b) in &tb {
                if !pairable(roles_a, roles_b) {
                    continue;
                }
                let score = tally_a.combine(&tally_b).score(self.scorer.score_type);
                let amines = favor.ends(a, site_a, roles_a, b, site_b, roles_b);
                if best
                    .as_ref()
                    .is_none_or(|(n, e)| score > e.score || (score == e.score && amines > *n))
                {
                    best = Some((
                        amines,
                        PairEval {
                            score,
                            site_a,
                            site_b,
                            tally_a,
                            tally_b,
                        },
                    ));
                }
            }
        }
        best.map(|(_, eval)| eval)
    }

    /// Best pair of link sites for a loop-link on a single peptide
    fn score_loop(
        &self,
        query: &ProcessedSpectrum,
        a: &Peptide,
        sites: &[(usize, u8)],
        max_fragment_charge: u8,
    ) -> Option<(f64, usize, usize, Tally)> {
        let db = self.scorer.db;
        // on equal scores, the pair of sites with more amine ends (`favor_lysine`)
        let favor = self.amine_favor;
        let mut best: Option<(f64, usize, usize, Tally)> = None;
        let mut best_amines = 0u8;
        for (x, &(first, roles_first)) in sites.iter().enumerate() {
            for &(second, roles_second) in &sites[x + 1..] {
                if !pairable(roles_first, roles_second) {
                    continue;
                }
                let ions = chain_ions(
                    a,
                    &db.modifications,
                    &db.ion_kinds,
                    Link::Loop {
                        first,
                        second,
                        shift: self.settings.linker_mass(),
                    },
                );
                let tol = self.scorer.fragment_tol;
                // a disulfide's ring may open: fragments of one peptide, at their
                // monoisotopic peak (see `pair_chain_tally`)
                let tally = match_ions(query, &ions, max_fragment_charge, tol, self.fragment_isotopes)
                    .combine(&match_ions(query, &self.ring_ions(a, first, second), max_fragment_charge, tol, false));
                if tally.matched() < self.settings.min_chain_peaks {
                    continue;
                }
                let score = tally.score(self.scorer.score_type);
                let amines = favor.ends(a, first, roles_first, a, second, roles_second);
                if best.as_ref().is_none_or(|b| score > b.0 || (score == b.0 && amines > best_amines)) {
                    best = Some((score, first, second, tally));
                    best_amines = amines;
                }
            }
        }
        best
    }

    /// Search one MS2 spectrum. Returns up to `scorer.report_psms` matches,
    /// best first.
    pub fn score(&self, query: &ProcessedSpectrum) -> Vec<CrosslinkMatch> {
        with_ims(query, self.score_spectrum(query))
    }

    /// Search many MS2 spectra: what [`Self::score`] finds in each, in their
    /// order. `done` is told of each spectrum searched. The spectra are taken
    /// in order, so the first ones are done first (a file of a batch is done
    /// long before the next file is).
    ///
    /// A device kernel (`gpu`) gets the chain filter of a block of spectra,
    /// every precursor hypothesis of each, in one call, so that it pays its
    /// round trip once per batch instead of once per spectrum and hypothesis.
    /// While it works on a block, the CPU finishes the block before.
    pub fn score_many(
        &self,
        spectra: &[&ProcessedSpectrum],
        done: &(dyn Fn(&ProcessedSpectrum) + Sync),
    ) -> Vec<Vec<CrosslinkMatch>> {
        // the doublet search and the ETD disulfide search use no chain kernel
        let kernel = match self.kernel {
            Some(kernel) if kernel.batches() && !self.settings.is_cleavable() && !self.settings.disulfide_etd => kernel,
            _ => {
                return crate::parallel::par_map_in_order(spectra, |query| {
                    let found = self.score(query);
                    done(query);
                    found
                })
            }
        };
        let mut out = Vec::with_capacity(spectra.len());
        let mut pending: Option<(&[&ProcessedSpectrum], Vec<Option<Vec<Hypothesis>>>, Vec<Vec<Survivor>>)> = None;
        for block in spectra.chunks(SPECTRA_PER_KERNEL_CALL) {
            let hypotheses: Vec<Option<Vec<Hypothesis>>> = block.iter().map(|q| self.reflect_hypotheses(q)).collect();
            let queries: Vec<(&ProcessedSpectrum, KernelParams)> = block
                .iter()
                .zip(&hypotheses)
                .flat_map(|(query, h)| h.iter().flatten().map(move |h| (*query, h.params)))
                .collect();
            let previous = pending.take();
            let (survivors, finished) = rayon::join(
                || kernel.survivors_many(&queries),
                || previous.map(|(block, h, s)| self.finish_block(block, h, s, done)),
            );
            out.extend(finished.into_iter().flatten());
            pending = Some((block, hypotheses, survivors));
        }
        out.extend(pending.map(|(block, h, s)| self.finish_block(block, h, s, done)).into_iter().flatten());
        out
    }

    /// The matches of a block of spectra from their survivors (one list per
    /// hypothesis, spectrum after spectrum)
    fn finish_block(
        &self,
        block: &[&ProcessedSpectrum],
        hypotheses: Vec<Option<Vec<Hypothesis>>>,
        survivors: Vec<Vec<Survivor>>,
        done: &(dyn Fn(&ProcessedSpectrum) + Sync),
    ) -> Vec<Vec<CrosslinkMatch>> {
        let mut survivors = survivors.into_iter();
        let per_spectrum: Vec<Vec<Vec<Survivor>>> = hypotheses
            .iter()
            .map(|h| survivors.by_ref().take(h.as_ref().map_or(0, Vec::len)).collect())
            .collect();
        block
            .par_iter()
            .zip(hypotheses.par_iter())
            .zip(per_spectrum.into_par_iter())
            .map(|((query, hypotheses), survivors)| {
                let found = match hypotheses {
                    Some(hypotheses) => with_ims(query, self.reflect_matches(query, hypotheses, survivors)),
                    None => Vec::new(),
                };
                done(query);
                found
            })
            .collect()
    }

    /// A spectrum's precursor hypotheses before isotope errors, as
    /// The charges `precursor` is searched at, each with its neutral mass and
    /// the isotope errors to try (lowest, highest): its recorded charge, else
    /// every charge of `precursor_charge` its ion mobility allows
    /// (`allowed_charges`, Bruker files; not with `precursors` `instrument`)
    pub(crate) fn precursor_hypotheses(&self, precursor: &Precursor) -> Vec<(f32, u8, i8, i8)> {
        let sc = self.scorer;
        let corrected = self.settings.precursors != PrecursorSource::Instrument;
        // Sage operates on masses without protons; [M] instead of [MH+]
        let mz = precursor.mz - PROTON;
        let charges: Vec<u8> = match precursor.charge {
            Some(z) if !sc.override_precursor_charge => vec![z],
            _ => (sc.min_precursor_charge..=sc.max_precursor_charge)
                .filter(|&z| !corrected || precursor.allowed_charges.map_or(true, |m| z < 32 && m & (1 << z) != 0))
                .collect(),
        };
        charges
            .into_iter()
            .map(|charge| (mz * charge as f32, charge, sc.min_isotope_err, sc.max_isotope_err))
            .collect()
    }

    /// Every precursor's hypotheses ([`Self::precursor_hypotheses`]): each of
    /// its precursors (the instrument's first, then any found in its MS1 scans
    /// or listed for it) as (precursor index, mass, charge, lowest and highest
    /// isotope error). A precursor the same as one before it at a charge adds
    /// nothing.
    fn precursor_charges(&self, query: &ProcessedSpectrum) -> Vec<(u8, f32, u8, i8, i8)> {
        let mut out: Vec<(u8, f32, u8, i8, i8)> = Vec::new();
        for (index, precursor) in query.precursors.iter().enumerate().take(u8::MAX as usize) {
            for (mass, charge, lo, hi) in self.precursor_hypotheses(precursor) {
                if !out.iter().any(|&(_, m, z, _, _)| z == charge && (m - mass).abs() <= 1e-6 * mass) {
                    out.push((index as u8, mass, charge, lo, hi));
                }
            }
        }
        out
    }

    fn score_spectrum(&self, query: &ProcessedSpectrum) -> Vec<CrosslinkMatch> {
        let sc = self.scorer;
        let cfg = self.settings;
        let db = sc.db;

        if cfg.is_cleavable() {
            return self.score_cleavable(query);
        }
        if cfg.is_disulfide() && cfg.disulfide_etd {
            return self.score_released(query);
        }
        if let Some(kernel) = self.kernel {
            return self.score_reflect(query, kernel);
        }
        let hypotheses = self.precursor_charges(query);
        if hypotheses.is_empty() || db.peptides.is_empty() {
            return Vec::new();
        }
        let min_peptide_mass = db.peptides[0].monoisotopic;
        let linker_mass = cfg.linker_mass();

        let mut found: Vec<CrosslinkMatch> = Vec::new();
        let mut pairs_scored = 0u32;

        for (precursor, mass, charge, iso_lo, iso_hi) in hypotheses {
            let max_fc = frag_charge_bound(sc.max_fragment_charge, charge);

            let largest = sc
                .precursor_tol
                .bounds(mass - iso_lo as f32 * NEUTRON)
                .1;
            let seed_limit = if cfg.loop_links && !db.two_databases() {
                largest - linker_mass
            } else {
                largest - linker_mass - min_peptide_mass
            };
            if seed_limit < min_peptide_mass {
                continue;
            }

            let mut seen: HashSet<(u32, u32)> = HashSet::new();
            for seed in self.seeds(query, seed_limit, max_fc) {
                let a = &db[seed];
                let sites_a = cfg.link_site_roles(a);
                if sites_a.is_empty() {
                    continue;
                }

                for iso in iso_lo..=iso_hi {
                    let m = mass - iso as f32 * NEUTRON;
                    let (lo, hi) = sc.precursor_tol.bounds(m);

                    // Loop-link: one peptide plus the linker explains the precursor
                    let loop_mass = a.monoisotopic + linker_mass;
                    if cfg.loop_links
                        && !db.two_databases()
                        && sites_a.len() >= 2
                        && loop_mass >= lo
                        && loop_mass <= hi
                        && seen.insert((seed.0, u32::MAX))
                    {
                        pairs_scored += 1;
                        if let Some((score, first, second, tally)) =
                            self.score_loop(query, a, &sites_a, max_fc)
                        {
                            found.push(CrosslinkMatch {
                                psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
                                spec_id: query.id.clone(),
                                file_id: query.file_id,
                                kind: LinkKind::Loop,
                                class: PairClass::of(a.decoy, a.decoy),
                                alpha: seed,
                                beta: None,
                                alpha_site: first as u16,
                                beta_site: second as u16,
                                intra_protein: true,
                                charge,
                                precursor,
                                rt: query.scan_start_time,
                                expmass: mass,
                                calcmass: loop_mass,
                                precursor_ppm: ppm_delta(mass, iso, loop_mass),
                                isotope_error: iso as f32 * NEUTRON,
                                hyperscore: score,
                                alpha_score: score,
                                alpha_matched: tally.matched(),
                                ..Default::default()
                            });
                        }
                    }

                    // Inter-peptide link: the partner's mass is fixed by the precursor
                    let target_lo = lo - linker_mass - a.monoisotopic;
                    let target_hi = hi - linker_mass - a.monoisotopic;
                    if target_hi < min_peptide_mass {
                        continue;
                    }
                    let start = db.peptides.partition_point(|p| p.monoisotopic < target_lo);
                    for (offset, b) in db.peptides[start..]
                        .iter()
                        .take_while(|p| p.monoisotopic <= target_hi)
                        .take(MAX_PARTNERS_PER_SEED)
                        .enumerate()
                    {
                        let partner = PeptideIx((start + offset) as u32);
                        // SILAC: both peptides from one population of cells;
                        // two databases: one peptide from each
                        if !db.may_crosslink(seed, partner) {
                            continue;
                        }
                        let key = (seed.0.min(partner.0), seed.0.max(partner.0));
                        if !seen.insert(key) {
                            continue;
                        }
                        let sites_b = cfg.link_site_roles(b);
                        if sites_b.is_empty() {
                            continue;
                        }
                        pairs_scored += 1;
                        let Some(eval) =
                            self.score_pair(query, a, b, &sites_a, &sites_b, max_fc)
                        else {
                            continue;
                        };

                        let score_a = eval.tally_a.score(sc.score_type);
                        let score_b = eval.tally_b.score(sc.score_type);
                        // alpha is the better-supported chain
                        let swap = score_b > score_a;
                        let (alpha, beta, a_site, b_site, a_score, b_score, a_n, b_n) = if swap {
                            (
                                partner,
                                seed,
                                eval.site_b,
                                eval.site_a,
                                score_b,
                                score_a,
                                eval.tally_b.matched(),
                                eval.tally_a.matched(),
                            )
                        } else {
                            (
                                seed,
                                partner,
                                eval.site_a,
                                eval.site_b,
                                score_a,
                                score_b,
                                eval.tally_a.matched(),
                                eval.tally_b.matched(),
                            )
                        };
                        let calc = a.monoisotopic + b.monoisotopic + linker_mass;
                        found.push(CrosslinkMatch {
                            psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
                            spec_id: query.id.clone(),
                            file_id: query.file_id,
                            kind: LinkKind::Inter,
                            class: PairClass::of(a.decoy, b.decoy),
                            alpha,
                            beta: Some(beta),
                            alpha_site: a_site as u16,
                            beta_site: b_site as u16,
                            intra_protein: a.proteins.iter().any(|p| b.proteins.contains(p)),
                            charge,
                            precursor,
                            rt: query.scan_start_time,
                            expmass: mass,
                            calcmass: calc,
                            precursor_ppm: ppm_delta(mass, iso, calc),
                            isotope_error: iso as f32 * NEUTRON,
                            hyperscore: eval.score,
                            alpha_score: a_score,
                            beta_score: b_score,
                            alpha_matched: a_n,
                            beta_matched: b_n,
                            ..Default::default()
                        });
                    }
                }
            }
        }

        self.finalize(query, found, pairs_scored)
    }

    /// Assemble the match for an inter-peptide pair; `a`/`b` are database indices
    #[allow(clippy::too_many_arguments)]
    fn inter_match(
        &self,
        query: &ProcessedSpectrum,
        a: PeptideIx,
        b: PeptideIx,
        eval: &PairEval,
        charge: u8,
        mass: f32,
        iso: i8,
    ) -> CrosslinkMatch {
        let sc = self.scorer;
        let db = sc.db;
        let (pa, pb) = (&db[a], &db[b]);
        let score_a = eval.tally_a.score(sc.score_type);
        let score_b = eval.tally_b.score(sc.score_type);
        // alpha is the better-supported chain
        let swap = score_b > score_a;
        let (alpha, beta, a_site, b_site, a_score, b_score, a_n, b_n) = if swap {
            (b, a, eval.site_b, eval.site_a, score_b, score_a, eval.tally_b.matched(), eval.tally_a.matched())
        } else {
            (a, b, eval.site_a, eval.site_b, score_a, score_b, eval.tally_a.matched(), eval.tally_b.matched())
        };
        let calc = pa.monoisotopic + pb.monoisotopic + self.settings.linker_mass();
        CrosslinkMatch {
            psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
            spec_id: query.id.clone(),
            file_id: query.file_id,
            kind: LinkKind::Inter,
            class: PairClass::of(pa.decoy, pb.decoy),
            alpha,
            beta: Some(beta),
            alpha_site: a_site as u16,
            beta_site: b_site as u16,
            intra_protein: pa.proteins.iter().any(|p| pb.proteins.contains(p)),
            charge,
            rt: query.scan_start_time,
            expmass: mass,
            calcmass: calc,
            precursor_ppm: ppm_delta(mass, iso, calc),
            isotope_error: iso as f32 * NEUTRON,
            hyperscore: eval.score,
            alpha_score: a_score,
            beta_score: b_score,
            alpha_matched: a_n,
            beta_matched: b_n,
            ..Default::default()
        }
    }

    /// Non-cleavable search by chain reflection (see `crosslink_kernel`).
    ///
    /// 1. A [`ChainKernel`] scores *every* peptide on its own, with its
    ///    link-residue ions shifted by `M - m(peptide)`, and returns survivors.
    /// 2. Survivors are joined on mass: `m(B) = M - linker - m(A)`.
    /// 3. The best `candidates` pairs by surrogate score are re-scored exactly
    ///    with the real partner mass (the same scoring as the `cpu` backend).
    /// 4. Loop-links: peptides whose mass plus linker equals the precursor are
    ///    looked up directly, since no partner is involved.
    fn score_reflect(&self, query: &ProcessedSpectrum, kernel: &dyn ChainKernel) -> Vec<CrosslinkMatch> {
        let Some(hypotheses) = self.reflect_hypotheses(query) else {
            return Vec::new();
        };
        let survivors = hypotheses.iter().map(|h| kernel.survivors(query, &h.params)).collect();
        self.reflect_matches(query, &hypotheses, survivors)
    }

    /// The precursor hypotheses of a spectrum (charges, then isotope errors)
    /// and the chain filter's parameters of each; `None` without a precursor
    /// or peptides
    fn reflect_hypotheses(&self, query: &ProcessedSpectrum) -> Option<Vec<Hypothesis>> {
        let sc = self.scorer;
        let cfg = self.settings;
        let hypotheses = self.precursor_charges(query);
        if hypotheses.is_empty() || sc.db.peptides.is_empty() {
            return None;
        }
        let mut out = Vec::new();
        for (precursor, mass, charge, iso_lo, iso_hi) in hypotheses {
            let max_fc = frag_charge_bound(sc.max_fragment_charge, charge);
            for iso in iso_lo..=iso_hi {
                let m = mass - iso as f32 * NEUTRON;
                let (lo, hi) = sc.precursor_tol.bounds(m);
                let params = KernelParams {
                    precursor_mass: m,
                    max_fragment_charge: max_fc,
                    fragment_tol: sc.fragment_tol.into(),
                    slack: (m - lo).abs().max((hi - m).abs()),
                    min_matched: cfg.min_chain_peaks,
                    max_survivors: cfg.chain_survivors,
                };
                out.push(Hypothesis { precursor, charge, mass, iso, lo, hi, max_fc, params });
            }
        }
        Some(out)
    }

    /// The matches of a spectrum from its hypotheses' chain-filter survivors
    fn reflect_matches(
        &self,
        query: &ProcessedSpectrum,
        hypotheses: &[Hypothesis],
        survivors: Vec<Vec<Survivor>>,
    ) -> Vec<CrosslinkMatch> {
        let sc = self.scorer;
        let cfg = self.settings;
        let db = sc.db;
        let linker = cfg.linker_mass();

        let mut found: Vec<CrosslinkMatch> = Vec::new();
        let mut pairs_scored = 0u32;
        let mut seen: HashSet<(u32, u32)> = HashSet::new();

        for (h, survivors) in hypotheses.iter().zip(survivors) {
            let &Hypothesis { precursor, charge, mass, iso, lo, hi, max_fc, .. } = h;
            {
                // ---- loop-links: one peptide + linker explains the precursor
                if cfg.loop_links && !db.two_databases() {
                    let start = db.peptides.partition_point(|p| p.monoisotopic < lo - linker);
                    for (offset, a) in db.peptides[start..]
                        .iter()
                        .take_while(|p| p.monoisotopic <= hi - linker)
                        .take(MAX_PARTNERS_PER_SEED)
                        .enumerate()
                    {
                        let ix = (start + offset) as u32;
                        let sites = cfg.link_site_roles(a);
                        if sites.len() < 2 || !seen.insert((ix, u32::MAX)) {
                            continue;
                        }
                        pairs_scored += 1;
                        if let Some((score, first, second, tally)) = self.score_loop(query, a, &sites, max_fc) {
                            let calc = a.monoisotopic + linker;
                            found.push(CrosslinkMatch {
                                psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
                                spec_id: query.id.clone(),
                                file_id: query.file_id,
                                kind: LinkKind::Loop,
                                class: PairClass::of(a.decoy, a.decoy),
                                alpha: PeptideIx(ix),
                                beta: None,
                                alpha_site: first as u16,
                                beta_site: second as u16,
                                intra_protein: true,
                                charge,
                                precursor,
                                rt: query.scan_start_time,
                                expmass: mass,
                                calcmass: calc,
                                precursor_ppm: ppm_delta(mass, iso, calc),
                                isotope_error: iso as f32 * NEUTRON,
                                hyperscore: score,
                                alpha_score: score,
                                alpha_matched: tally.matched(),
                                ..Default::default()
                            });
                        }
                    }
                }

                // ---- inter-peptide links: the chain filter's survivors joined on mass
                let masses = survivors
                    .iter()
                    .map(|s| db.peptides[s.peptide as usize].monoisotopic)
                    .collect::<Vec<_>>();

                let mut candidates: Vec<(f32, usize, usize)> = Vec::new();
                for (i, sa) in survivors.iter().enumerate() {
                    let target = masses[i];
                    let (t_lo, t_hi) = (lo - linker - target, hi - linker - target);
                    let first = masses.partition_point(|&x| x < t_lo).max(i);
                    for j in first..survivors.len() {
                        if masses[j] > t_hi {
                            break;
                        }
                        candidates.push((sa.score + survivors[j].score, i, j));
                    }
                }
                candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
                candidates.truncate(cfg.candidates);

                for (_, i, j) in candidates {
                    let (ix_a, ix_b) = (survivors[i].peptide, survivors[j].peptide);
                    if !db.may_crosslink(PeptideIx(ix_a), PeptideIx(ix_b)) || !seen.insert((ix_a, ix_b)) {
                        continue;
                    }
                    let (a, b) = (&db.peptides[ix_a as usize], &db.peptides[ix_b as usize]);
                    let (sites_a, sites_b) = (cfg.link_site_roles(a), cfg.link_site_roles(b));
                    if sites_a.is_empty() || sites_b.is_empty() {
                        continue;
                    }
                    pairs_scored += 1;
                    if let Some(eval) = self.score_pair(query, a, b, &sites_a, &sites_b, max_fc) {
                        let m = self.inter_match(query, PeptideIx(ix_a), PeptideIx(ix_b), &eval, charge, mass, iso);
                        found.push(CrosslinkMatch { precursor, ..m });
                    }
                }
            }
        }
        self.finalize(query, found, pairs_scored)
    }

    /// Rank candidate matches for one spectrum and keep the best `report_psms`
    fn finalize(&self, query: &ProcessedSpectrum, mut found: Vec<CrosslinkMatch>, mut pairs_scored: u32) -> Vec<CrosslinkMatch> {
        found.retain(|m| m.hyperscore.is_finite());
        if !self.settings.is_cleavable() {
            // cleavable links are evidenced by their stub doublets instead
            for m in &mut found {
                (m.alpha_linked, m.beta_linked) = self.linked_peaks(query, m);
            }
            let min = self.settings.min_linked_peaks;
            // ETD disulfides: a pair is evidenced by its released peptides instead
            let released = self.settings.is_disulfide() && self.settings.disulfide_etd;
            found.retain(|m| match m.beta {
                Some(_) if released => true,
                Some(_) => m.alpha_linked >= min && m.beta_linked >= min,
                None => m.alpha_linked >= min,
            });
        }
        // multivalent species compete with the pairs and loop-links for the spectrum
        // (their linked ions are checked per peptide while scoring)
        if self.settings.multivalent.is_some() {
            let (multi, scored) = self.score_multivalent(query);
            found.extend(multi.into_iter().filter(|m| m.hyperscore.is_finite()));
            pairs_scored += scored;
        }
        let guessed = !matches!(query.precursors.first().and_then(|p| p.charge), Some(_) if !self.scorer.override_precursor_charge);
        // the precursor m/z the file records, beside the one each match was made against
        let instrument_mz = query.precursors.first().map_or(f32::NAN, |p| p.mz);
        for m in &mut found {
            m.charge_guessed = guessed;
            m.instrument_mz = instrument_mz;
        }
        found.sort_by(|a, b| b.hyperscore.total_cmp(&a.hyperscore));
        let keep = self.scorer.report_psms.max(1);
        // from every candidate, before the cut to `report_psms`
        let leads = leads_over_next(&found, keep);
        let partner = partner_stats(&found, keep);
        found.truncate(keep);
        let db = self.scorer.db;
        for idx in 0..found.len() {
            found[idx].rank = idx as u32 + 1;
            found[idx].delta_next = leads[idx];
            found[idx].pairs_scored = pairs_scored;
            let p = partner[idx];
            found[idx].partners = p.partners;
            found[idx].partner_margin = p.margin;
            found[idx].partner_mean = p.mean;
            found[idx].partner_sd = p.sd;
            found[idx].stub_intensity = self.stub_intensity(query, &found[idx]);
            found[idx].rt_predicted = f32::NAN;
            found[idx].rt_error = f32::NAN;
            if let (LinkKind::Inter, Some(beta)) = (found[idx].kind, found[idx].beta) {
                found[idx].overlap = Overlap::of(&db[found[idx].alpha].sequence, &db[beta].sequence);
                let a = rt_composition(&db[found[idx].alpha], &db.modifications);
                let b = rt_composition(&db[beta], &db.modifications);
                found[idx].composition = std::array::from_fn(|k| a[k].saturating_add(b[k]));
            }
            if !self.linker_ions.is_empty() {
                let bits = self.diagnostic_ions(query, &found[idx]);
                found[idx].diagnostic = bits;
                if self.settings.diagnostic_scoring {
                    found[idx].diagnostic_bonus = self
                        .linker_ions
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| bits & (1 << i) != 0)
                        .map(|(_, ion)| ion.bonus)
                        .sum();
                }
            }
        }
        if self.scorer.annotate_matches {
            for m in found.iter_mut().filter(|m| m.kind != LinkKind::Multi) {
                m.fragments = Some(Box::new(self.annotate(query, m)));
            }
        }
        found
    }

    /// The matched fragment ions of a pair or loop-link (for spectral
    /// libraries): every backbone ion of both peptides, at each charge the
    /// search matches, at its most intense peak within the fragment tolerance.
    /// Ions containing a link site carry the partner peptide and the linker
    /// or, for MS-cleavable linkers, one of the linker's stubs (a disulfide's
    /// cysteine: a form its broken bond leaves, see
    /// [`CrosslinkSettings::cleaved_cysteine_forms`]); of these forms the one
    /// with the most intense peak is kept. Loop-links: ions containing both
    /// sites carry the linker (cleavable: or both arms' stubs; an ETD-opened
    /// disulfide: a hydrogen more), ions containing one site exist only for
    /// cleavable linkers (with a stub) and disulfides (with a form).
    pub fn annotate(&self, query: &ProcessedSpectrum, m: &CrosslinkMatch) -> Vec<LinkedFragment> {
        let db = self.scorer.db;
        let mods = &db.modifications;
        let max_fc = frag_charge_bound(self.scorer.max_fragment_charge, m.charge);
        let tol = self.scorer.fragment_tol;
        let linker = self.settings.linker_mass();
        let stubs: Vec<f32> = self
            .settings
            .stubs()
            .map(|s| s.arms().iter().flat_map(|arm| arm.all()).collect())
            .unwrap_or_default();
        // cleavable loop-links: stubs on both residues, one arm's short stub
        let mut loop_both: Vec<f32> = Vec::new();
        if let Some(cleavable) = self.settings.stubs() {
            let arms = cleavable.arms();
            for x in &arms {
                for y in &arms {
                    for long in std::iter::once(y.long).chain(y.alt.iter().copied()) {
                        let sum = x.short + long;
                        if loop_both.iter().all(|b| (b - sum).abs() > 1e-3) {
                            loop_both.push(sum);
                        }
                    }
                }
            }
        }
        let mut out = Vec::new();
        let mut chain = |which: u8, peptide: &Peptide, sites: &[usize], partner: f32| {
            let len = peptide.sequence.len();
            for &kind in &db.ion_kinds {
                let n_terminal = matches!(kind, Kind::A | Kind::B | Kind::C);
                for (idx, ion) in IonSeries::new(peptide, kind, mods).enumerate() {
                    let inside = sites
                        .iter()
                        .filter(|&&site| if n_terminal { idx >= site } else { idx < site })
                        .count();
                    // a disulfide's cysteine may also have lost its partner
                    let cleaved = self.cleaved.iter().copied();
                    let shifts: Vec<f32> = match (sites.len(), inside) {
                        (_, 0) => vec![0.0],
                        (1, _) => std::iter::once(partner + linker).chain(stubs.iter().copied()).chain(cleaved).collect(),
                        (_, 1) => stubs.iter().copied().chain(cleaved).collect(),
                        _ => std::iter::once(linker)
                            .chain(loop_both.iter().copied())
                            .chain(self.ring_both.iter().copied())
                            .collect(),
                    };
                    let number = if n_terminal { idx + 1 } else { len.saturating_sub(1 + idx) };
                    for charge in 1..max_fc {
                        let mut best: Option<(usize, f32, usize)> = None;
                        for &shift in &shifts {
                            // a disulfide's broken-bond forms at their monoisotopic
                            // peak only, as they are scored (`pair_chain_tally`)
                            let broken = inside > 0 && (self.cleaved.contains(&shift) || self.ring_both.contains(&shift));
                            let isotopes = self.fragment_isotopes && !broken;
                            if let Some((peak, isotope)) =
                                ion_peak(query, ion.monoisotopic_mass + shift, charge, tol, isotopes)
                            {
                                if best.map_or(true, |(b, _, _)| query.intensities[peak] > query.intensities[b]) {
                                    best = Some((peak, shift, isotope));
                                }
                            }
                        }
                        if let Some((peak, shift, isotope)) = best {
                            let fragment_charge = query.charges[peak].max(charge);
                            out.push(LinkedFragment {
                                peptide: which,
                                kind,
                                number: number as u16,
                                charge: fragment_charge,
                                // the peak matched: the monoisotopic one, or an isotope peak of a heavy ion
                                mz: (ion.monoisotopic_mass + shift + isotope as f32 * NEUTRON) / fragment_charge as f32
                                    + crate::mass::PROTON,
                                intensity: query.intensities[peak],
                                linked: shift != 0.0,
                                shift,
                            });
                        }
                    }
                }
            }
        };
        let alpha = &db[m.alpha];
        match m.beta {
            Some(beta) => {
                let beta = &db[beta];
                chain(0, alpha, &[m.alpha_site as usize], beta.monoisotopic);
                chain(1, beta, &[m.beta_site as usize], alpha.monoisotopic);
            }
            None => chain(0, alpha, &[m.alpha_site as usize, m.beta_site as usize], 0.0),
        }
        out
    }

    /// Matched ions carrying the linker on each chain of a non-cleavable match
    fn linked_peaks(&self, query: &ProcessedSpectrum, m: &CrosslinkMatch) -> (u16, u16) {
        let db = self.scorer.db;
        let max_fc = frag_charge_bound(self.scorer.max_fragment_charge, m.charge);
        let count = |peptide: &Peptide, link: Link| {
            let ions = linked_ions(peptide, &db.modifications, &db.ion_kinds, link);
            match_ions(query, &ions, max_fc, self.scorer.fragment_tol, self.fragment_isotopes).matched()
        };
        let linker = self.settings.linker_mass();
        let a = &db[m.alpha];
        match m.beta {
            None => {
                let (first, second) = (m.alpha_site as usize, m.beta_site as usize);
                let link = Link::Loop { first, second, shift: linker };
                let mut linked = count(a, link);
                // ETD opens a disulfide's ring before the backbone breaks:
                // its ring ions are the link's evidence too
                if self.settings.disulfide_etd {
                    let ring = self.ring_ions(a, first, second);
                    linked += match_ions(query, &ring, max_fc, self.scorer.fragment_tol, false).matched();
                }
                (linked, 0)
            }
            Some(beta) => {
                let b = &db[beta];
                let on_a = Link::Single { site: m.alpha_site as usize, shift: b.monoisotopic + linker };
                let on_b = Link::Single { site: m.beta_site as usize, shift: a.monoisotopic + linker };
                (count(a, on_a), count(b, on_b))
            }
        }
    }

    /// Peptides whose mass lies within the fragment tolerance of `mass`
    fn peptides_with_mass(&self, mass: f32) -> std::ops::Range<usize> {
        let peptides = &self.scorer.db.peptides;
        let (lo, hi) = self.scorer.fragment_tol.bounds(mass);
        let start = peptides.partition_point(|p| p.monoisotopic < lo);
        let len = peptides[start..]
            .iter()
            .take_while(|p| p.monoisotopic <= hi)
            .take(MAX_PARTNERS_PER_SEED)
            .count();
        start..start + len
    }

    /// Best link site for one peptide carrying a single cleavable-linker stub,
    /// separately for each end of the linker: `[best SITE1 site, best SITE2 site]`
    /// (identical for homobifunctional reagents).
    ///
    /// Fragment ions that contain the linked residue carry *a* stub of the
    /// linker arm on this peptide, but which one (short, long, or alt) is not
    /// known, so each is a candidate; ions outside the linked residue are
    /// ordinary linear ions.
    fn score_stubbed_chain(
        &self,
        query: &ProcessedSpectrum,
        peptide: &Peptide,
        arm: &ArmStubs,
        max_fragment_charge: u8,
    ) -> [Option<(usize, Tally)>; 2] {
        let db = self.scorer.db;
        let sites = self.settings.link_site_roles(peptide);
        if sites.is_empty() {
            return [None, None];
        }
        let all_stubs = arm.all();
        // per end: site, tally, score, and whether the site is an amine that
        // end favours (it wins a tie of scores, `favor_lysine`)
        let mut best: [Option<(usize, Tally, f64, bool)>; 2] = [None, None];
        for &(site, roles) in &sites {
            let with_stub = |shift: f32| {
                chain_ions(
                    peptide,
                    &db.modifications,
                    &db.ion_kinds,
                    Link::Single { site, shift },
                )
            };
            let unshifted = with_stub(0.0);
            let mut ions: Vec<(Kind, f32)> = Vec::with_capacity(unshifted.len() * 2);
            // Ions without the linked residue are the same whatever the stub
            let first = with_stub(all_stubs[0]);
            for (plain, shifted) in unshifted.iter().zip(&first) {
                if plain.1 == shifted.1 {
                    ions.push(*plain);
                }
            }
            for &stub in &all_stubs {
                for (plain, shifted) in unshifted.iter().zip(with_stub(stub)) {
                    if plain.1 != shifted.1 {
                        ions.push(shifted);
                    }
                }
            }
            let tally = match_ions(query, &ions, max_fragment_charge, self.scorer.fragment_tol, self.fragment_isotopes);
            if tally.matched() < self.settings.min_chain_peaks {
                continue;
            }
            let score = tally.score(self.scorer.score_type);
            for (end, role) in [SITE1, SITE2].into_iter().enumerate() {
                if roles & role == 0 {
                    continue;
                }
                let amine = self.amine_favor.at(peptide, site, role);
                if best[end].as_ref().is_none_or(|b| score > b.2 || (score == b.2 && amine && !b.3)) {
                    best[end] = Some((site, tally, score, amine));
                }
            }
        }
        best.map(|b| b.map(|(site, tally, _, _)| (site, tally)))
    }

    /// Best pair of link sites for a loop-link of an MS-cleavable linker on one
    /// peptide (see [`cleaved_loop_ions`]): `(score, first, second, tally,
    /// matched ring ions)`. A site pair needs `min_linked_peaks` matched ring
    /// ions, the ions only an opened loop-link gives.
    fn score_cleavable_loop(
        &self,
        query: &ProcessedSpectrum,
        peptide: &Peptide,
        stubs: &CleavableStubs,
        max_fragment_charge: u8,
    ) -> Option<(f64, usize, usize, Tally, u16)> {
        let db = self.scorer.db;
        let tol = self.scorer.fragment_tol;
        let sites = self.settings.link_site_roles(peptide);
        let arms = stubs.arms();
        let mut best: Option<(f64, usize, usize, Tally, u16)> = None;
        // on equal scores, the pair of sites with more amine ends (`favor_lysine`)
        let mut best_amines = 0u8;
        for (x, &(first, roles_first)) in sites.iter().enumerate() {
            for &(second, roles_second) in &sites[x + 1..] {
                if !pairable(roles_first, roles_second) {
                    continue;
                }
                let amines = self.amine_favor.ends(peptide, first, roles_first, peptide, second, roles_second);
                for (arm_first, arm_second) in stubs.arm_pairs() {
                    let (all, ring) = cleaved_loop_ions(
                        peptide,
                        &db.modifications,
                        &db.ion_kinds,
                        first,
                        second,
                        &arms[arm_first],
                        &arms[arm_second],
                        self.settings.linker_mass(),
                    );
                    let tally = match_ions(query, &all, max_fragment_charge, tol, self.fragment_isotopes);
                    if tally.matched() < self.settings.min_chain_peaks {
                        continue;
                    }
                    let ring_matched = match_ions(query, &ring, max_fragment_charge, tol, self.fragment_isotopes).matched();
                    if ring_matched < self.settings.min_linked_peaks {
                        continue;
                    }
                    let score = tally.score(self.scorer.score_type);
                    if best.as_ref().is_none_or(|b| score > b.0 || (score == b.0 && amines > best_amines)) {
                        best = Some((score, first, second, tally, ring_matched));
                        best_amines = amines;
                    }
                }
            }
        }
        best
    }

    /// Disulfides in ETD and EThcD spectra (`disulfide_etd`), found as SlinkS
    /// finds them (Liu, van Breukelen & Heck, Mol Cell Proteomics 2014).
    ///
    /// 1. ETD breaks the S-S bond before the backbone and releases both
    ///    peptides, charge-reduced: one with a thiol, the other with a thiyl
    ///    radical ([`RELEASED_CYSTEINE`]). Each peak, at each charge below
    ///    the precursor's, is tried as either.
    /// 2. A released peptide's mass gives peptide A, and the precursor that
    ///    of its partner: `m(B) = M - m(A) - linker`, in a window as wide as
    ///    the precursor tolerance plus A's peak. B's own released peak counts
    ///    as evidence (`stub_peaks`: 1, or 2 with it) and is not required: a
    ///    2+ precursor releases only one charged peptide.
    /// 3. Each pair is scored as the non-cleavable search scores it
    ///    ([`Self::score_pair`]): a fragment that holds a cysteine carries
    ///    the partner, or a form the broken bond leaves
    ///    ([`CrosslinkSettings::cleaved_cysteine_forms`]). It needs no
    ///    linked ions (`min_linked_peaks`): the released peptides are its
    ///    evidence of the link.
    ///
    /// Loop-links release nothing: they are searched as the non-cleavable
    /// search does, with the opened ring's ions as their linked ions.
    fn score_released(&self, query: &ProcessedSpectrum) -> Vec<CrosslinkMatch> {
        let sc = self.scorer;
        let cfg = self.settings;
        let db = sc.db;
        let hypotheses = self.precursor_charges(query);
        if hypotheses.is_empty() || db.peptides.is_empty() {
            return Vec::new();
        }
        let min_peptide_mass = db.peptides[0].monoisotopic;
        let linker = cfg.linker_mass();
        let [thiol, thiyl] = RELEASED_CYSTEINE;

        let mut found: Vec<CrosslinkMatch> = Vec::new();
        let mut pairs_scored = 0u32;
        for (precursor, mass, charge, iso_lo, iso_hi) in hypotheses {
            let max_fc = frag_charge_bound(sc.max_fragment_charge, charge);
            // the released peptides share the precursor's charges less the one
            // the electron neutralised
            let peaks = neutral_candidates(query, charge.saturating_sub(1).max(1));
            let has_peak = |target: f32| -> bool {
                let (lo, hi) = sc.fragment_tol.bounds(target);
                let i = peaks.partition_point(|&x| x < lo);
                i < peaks.len() && peaks[i] <= hi
            };
            // a heavy peptide's isotope peaks count too (`fragment_isotopes`)
            let steps = |mass: f32| if self.fragment_isotopes { fragment_isotope_steps(mass) } else { 0 };
            let released = |p: &Peptide| {
                RELEASED_CYSTEINE.iter().any(|&form| {
                    let mass = p.monoisotopic + form;
                    (0..=steps(mass)).any(|k| has_peak(mass + k as f32 * NEUTRON))
                })
            };
            // each pair and loop-link once per precursor hypothesis
            let mut seen: HashSet<(u32, u32)> = HashSet::new();
            for iso in iso_lo..=iso_hi {
                let m = mass - iso as f32 * NEUTRON;
                let (plo, phi) = sc.precursor_tol.bounds(m);

                // loop-links: one peptide plus the bond explains the precursor
                if cfg.loop_links && !db.two_databases() {
                    let start = db.peptides.partition_point(|p| p.monoisotopic < plo - linker);
                    for (offset, a) in db.peptides[start..]
                        .iter()
                        .take_while(|p| p.monoisotopic <= phi - linker)
                        .take(MAX_PARTNERS_PER_SEED)
                        .enumerate()
                    {
                        let ix = (start + offset) as u32;
                        let sites = cfg.link_site_roles(a);
                        if sites.len() < 2 || !seen.insert((ix, u32::MAX)) {
                            continue;
                        }
                        pairs_scored += 1;
                        if let Some((score, first, second, tally)) = self.score_loop(query, a, &sites, max_fc) {
                            let calc = a.monoisotopic + linker;
                            found.push(CrosslinkMatch {
                                psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
                                spec_id: query.id.clone(),
                                file_id: query.file_id,
                                kind: LinkKind::Loop,
                                class: PairClass::of(a.decoy, a.decoy),
                                alpha: PeptideIx(ix),
                                beta: None,
                                alpha_site: first as u16,
                                beta_site: second as u16,
                                intra_protein: true,
                                charge,
                                precursor,
                                rt: query.scan_start_time,
                                expmass: mass,
                                calcmass: calc,
                                precursor_ppm: ppm_delta(mass, iso, calc),
                                isotope_error: iso as f32 * NEUTRON,
                                hyperscore: score,
                                alpha_score: score,
                                alpha_matched: tally.matched(),
                                ..Default::default()
                            });
                        }
                    }
                }

                // pairs: a released peptide, either way round (and with a heavy
                // one, the peak one of its isotope peaks), and its partner
                for &peak in &peaks {
                    for (form, isotope) in [thiol, thiyl].into_iter().flat_map(|f| (0..=steps(peak)).map(move |k| (f, k))) {
                        let mass_a = peak - isotope as f32 * NEUTRON - form;
                        let mass_b = m - mass_a - linker;
                        if mass_a < min_peptide_mass || mass_b < min_peptide_mass {
                            continue;
                        }
                        // B's mass is as uncertain as the precursor and A's peak
                        let (flo, fhi) = sc.fragment_tol.bounds(peak);
                        let fa = (fhi - flo) / 2.0;
                        let (b_lo, b_hi) = (plo - mass_a - linker - fa, phi - mass_a - linker + fa);
                        for ix_a in self.peptides_with_mass(mass_a) {
                            let a = &db.peptides[ix_a];
                            let sites_a = cfg.link_site_roles(a);
                            if sites_a.is_empty() {
                                continue;
                            }
                            let start = db.peptides.partition_point(|p| p.monoisotopic < b_lo);
                            for (offset, b) in db.peptides[start..]
                                .iter()
                                .take_while(|p| p.monoisotopic <= b_hi)
                                .take(MAX_PARTNERS_PER_SEED)
                                .enumerate()
                            {
                                let ix_b = start + offset;
                                let (pa, pb) = (PeptideIx(ix_a as u32), PeptideIx(ix_b as u32));
                                // the pair must fit the precursor
                                let calc = a.monoisotopic + b.monoisotopic + linker;
                                if calc < plo || calc > phi || !db.may_crosslink(pa, pb) {
                                    continue;
                                }
                                let key = (pa.0.min(pb.0), pa.0.max(pb.0));
                                if !seen.insert(key) {
                                    continue;
                                }
                                let sites_b = cfg.link_site_roles(b);
                                if sites_b.is_empty() {
                                    continue;
                                }
                                pairs_scored += 1;
                                let Some(eval) = self.score_pair(query, a, b, &sites_a, &sites_b, max_fc) else {
                                    continue;
                                };
                                let pair = self.inter_match(query, pa, pb, &eval, charge, mass, iso);
                                found.push(CrosslinkMatch {
                                    precursor,
                                    stub_peaks: released(a) as u8 + released(b) as u8,
                                    ..pair
                                });
                            }
                        }
                    }
                }
            }
        }
        self.finalize(query, found, pairs_scored)
    }

    /// Search for an MS-cleavable crosslink (DSSO, DSBU, ...).
    ///
    /// 1. A stub-bearing peptide appears in the spectrum as a *doublet*: two
    ///    of the stubs of its linker arm, a known distance apart. For DSSO
    ///    that is alkene + sulfenic acid (`short` + `long`), but the sulfenic
    ///    acid readily loses water to the thiol (`alt`), so alkene + thiol
    ///    (`short` + `alt`, 31.97 apart) counts as well; in many spectra it is
    ///    the only doublet there is.
    /// 2. A doublet gives the mass of its peptide A, and the precursor then
    ///    that of the partner: `m(B) = M - m(A) - linker`. That mass is as
    ///    uncertain as the precursor (in Da of the whole precursor, which is
    ///    much in ppm of a small B) plus A's peak, so B's window is sized from
    ///    the precursor tolerance, and the pair must fit it. B's own stub
    ///    peaks are counted as evidence (`stub_peaks`) but not required
    ///    (`require_complete_doublets`: a doublet of B as well): often only
    ///    one of the two peptides shows any. For symmetric linkers both arms
    ///    are alike; an asymmetric linker (cliXlink) is tried both ways round,
    ///    and B must show a stub of its own arm, the only sign of that arm.
    /// 3. Both peptide masses are therefore known; each is looked up in the
    ///    (mass-sorted) database and scored on its own as a linear peptide
    ///    bearing a stub. No pairwise enumeration is needed.
    fn score_cleavable(&self, query: &ProcessedSpectrum) -> Vec<CrosslinkMatch> {
        let sc = self.scorer;
        let cfg = self.settings;
        let db = sc.db;
        let Some(stubs) = cfg.stubs() else {
            return Vec::new();
        };
        let hypotheses = self.precursor_charges(query);
        if hypotheses.is_empty() || db.peptides.is_empty() {
            return Vec::new();
        }
        let min_peptide_mass = db.peptides[0].monoisotopic;
        let arms = stubs.arms();
        let linker = cfg.linker_mass();

        let mut found: Vec<CrosslinkMatch> = Vec::new();
        let mut pairs_scored = 0u32;
        // (peptide, arm) -> best site per linker end
        let mut chain_cache: HashMap<(u32, usize), [Option<(usize, Tally)>; 2]> = HashMap::new();
        // Homobifunctional: both ends are alike, so one entry per peptide suffices
        let ends = if cfg.is_heterobifunctional() { 2 } else { 1 };

        for (precursor, mass, charge, iso_lo, iso_hi) in hypotheses {
            let max_fc = frag_charge_bound(sc.max_fragment_charge, charge);
            // Stub-peptide ions are charge-reduced precursors
            let peaks = neutral_candidates(query, charge.saturating_sub(1).max(1));
            let has_peak = |target: f32| -> bool {
                let (lo, hi) = sc.fragment_tol.bounds(target);
                let i = peaks.partition_point(|&x| x < lo);
                i < peaks.len() && peaks[i] <= hi
            };

            // each peptide pair once per precursor charge: the best-scoring way round
            let mut seen: HashMap<(u32, u32), usize> = HashMap::new();
            let mut loops_seen: HashSet<usize> = HashSet::new();
            for iso in iso_lo..=iso_hi {
                let m = mass - iso as f32 * NEUTRON;
                // the calculated masses this precursor accepts
                let (plo, phi) = sc.precursor_tol.bounds(m);

                // Loop-links: one peptide plus the linker explains the precursor;
                // the opened ring shows as stub-carrying fragment ions
                if cfg.loop_links && !db.two_databases() {
                    let (lo, hi) = (plo, phi);
                    let start = db.peptides.partition_point(|p| p.monoisotopic < lo - linker);
                    let end = db.peptides[start..]
                        .iter()
                        .take_while(|p| p.monoisotopic <= hi - linker)
                        .take(MAX_PARTNERS_PER_SEED)
                        .count();
                    for ix in start..start + end {
                        let p = &db.peptides[ix];
                        if !loops_seen.insert(ix) {
                            continue;
                        }
                        pairs_scored += 1;
                        let Some((score, first, second, tally, ring)) =
                            self.score_cleavable_loop(query, p, &stubs, max_fc)
                        else {
                            continue;
                        };
                        let calc = p.monoisotopic + linker;
                        found.push(CrosslinkMatch {
                            psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
                            spec_id: query.id.clone(),
                            file_id: query.file_id,
                            kind: LinkKind::Loop,
                            class: PairClass::of(p.decoy, p.decoy),
                            alpha: PeptideIx(ix as u32),
                            beta: None,
                            alpha_site: first as u16,
                            beta_site: second as u16,
                            intra_protein: true,
                            charge,
                            precursor,
                            rt: query.scan_start_time,
                            expmass: mass,
                            calcmass: calc,
                            precursor_ppm: ppm_delta(mass, iso, calc),
                            isotope_error: iso as f32 * NEUTRON,
                            hyperscore: score,
                            alpha_score: score,
                            alpha_matched: tally.matched(),
                            alpha_linked: ring,
                            ..Default::default()
                        });
                    }
                }

                for &(arm_a, arm_b) in &stubs.arm_pairs() {
                let (x, y) = (&arms[arm_a], &arms[arm_b]);
                for &a in &peaks {
                    // A's doublet on its arm, with `a` its short stub: short + long, or
                    // short + alt. (alt + long, DSSO's thiol and sulfenic acid, are a
                    // water apart, as is every fragment and its water loss: on real
                    // data that form added candidates and no identifications.)
                    let doublet = has_peak(a + x.delta()) || x.alt.iter().any(|&alt| alt > x.short && has_peak(a + (alt - x.short)));
                    if !doublet {
                        continue;
                    }
                    let mass_a = a - x.short;
                    let mass_b = m - mass_a - linker;
                    if mass_a < min_peptide_mass || mass_b < min_peptide_mass {
                        continue;
                    }
                    // B's mass is as uncertain as the precursor and A's peak
                    let (flo, fhi) = sc.fragment_tol.bounds(a);
                    let fa = (fhi - flo) / 2.0;
                    let (b_lo, b_hi) = (plo - mass_a - linker - fa, phi - mass_a - linker + fa);
                    // B's stub peaks on the other arm, at the mass of the peptide
                    // tried for B: evidence, required only on request (an asymmetric
                    // linker's second arm shows only in its own stubs: there one is)
                    let stubs_of_b = |peptide_mass: f32| -> u8 {
                        has_peak(peptide_mass + y.long) as u8 + has_peak(peptide_mass + y.short) as u8 + y.alt.iter().any(|&alt| has_peak(peptide_mass + alt)) as u8
                    };
                    let needed = if cfg.require_complete_doublets {
                        2
                    } else if arms.len() > 1 {
                        1
                    } else {
                        0
                    };
                    // (peptide, linker end, site, tally, chain score)
                    let mut side = |mass: f32, arm: usize, window: Option<(f32, f32)>| -> Vec<(u32, usize, usize, Tally, f64)> {
                        let mut v = Vec::new();
                        let range = match window {
                            Some((lo, hi)) => {
                                let start = db.peptides.partition_point(|p| p.monoisotopic < lo);
                                let len = db.peptides[start..].iter().take_while(|p| p.monoisotopic <= hi).take(MAX_PARTNERS_PER_SEED).count();
                                start..start + len
                            }
                            None => self.peptides_with_mass(mass),
                        };
                        for ix in range {
                            let entry = chain_cache.entry((ix as u32, arm)).or_insert_with(|| {
                                self.score_stubbed_chain(query, &db.peptides[ix], &arms[arm], max_fc)
                            });
                            for (end, best) in entry.iter().enumerate().take(ends) {
                                if let Some((site, tally)) = *best {
                                    v.push((ix as u32, end, site, tally, tally.score(sc.score_type)));
                                }
                            }
                        }
                        v.sort_by(|a, b| b.4.total_cmp(&a.4));
                        v.truncate(ends * MAX_CHAINS_PER_SIDE.min(cfg.candidates));
                        v
                    };
                    let side_a = side(mass_a, arm_a, None);
                    let side_b = side(mass_b, arm_b, Some((b_lo, b_hi)));

                    // Best end assignment per peptide pair: the two peptides must
                    // carry different ends of a heterobifunctional linker
                    let mut pairs: Vec<(u32, usize, Tally, f64, u32, usize, Tally, f64)> = Vec::new();
                    for &(ix_a, end_a, site_a, tally_a, score_a) in &side_a {
                        for &(ix_b, end_b, site_b, tally_b, score_b) in &side_b {
                            if ends == 2 && end_a == end_b {
                                continue;
                            }
                            if !db.may_crosslink(PeptideIx(ix_a), PeptideIx(ix_b)) {
                                continue;
                            }
                            // the pair must fit the precursor
                            let calc = db.peptides[ix_a as usize].monoisotopic + db.peptides[ix_b as usize].monoisotopic + linker;
                            if calc < plo || calc > phi {
                                continue;
                            }
                            if stubs_of_b(db.peptides[ix_b as usize].monoisotopic) < needed {
                                continue;
                            }
                            let pair = (ix_a, site_a, tally_a, score_a, ix_b, site_b, tally_b, score_b);
                            let joint = |p: &(u32, usize, Tally, f64, u32, usize, Tally, f64)| {
                                p.2.combine(&p.6).score(sc.score_type)
                            };
                            match pairs.iter_mut().find(|p| p.0 == ix_a && p.4 == ix_b) {
                                Some(p) if joint(&pair) > joint(p) => *p = pair,
                                Some(_) => {}
                                None => pairs.push(pair),
                            }
                        }
                    }

                    for (ix_a, site_a, tally_a, score_a, ix_b, site_b, tally_b, score_b) in pairs {
                        let key = (ix_a.min(ix_b), ix_a.max(ix_b));
                        let joint = tally_a.combine(&tally_b).score(sc.score_type);
                        let replace = match seen.get(&key) {
                            Some(&i) if found[i].hyperscore >= joint => continue,
                            Some(&i) => Some(i),
                            None => None,
                        };
                        if replace.is_none() {
                            pairs_scored += 1;
                        }
                        let (pa, pb) = (&db.peptides[ix_a as usize], &db.peptides[ix_b as usize]);
                        let calc = pa.monoisotopic + pb.monoisotopic + linker;
                        let swap = score_b > score_a;
                        let (alpha, beta, s_a, s_b, sc_a, sc_b, n_a, n_b) = if swap {
                            (ix_b, ix_a, site_b, site_a, score_b, score_a, tally_b, tally_a)
                        } else {
                            (ix_a, ix_b, site_a, site_b, score_a, score_b, tally_a, tally_b)
                        };
                        let csm = CrosslinkMatch {
                            psm_id: CSM_COUNTER.fetch_add(1, Ordering::Relaxed),
                            spec_id: query.id.clone(),
                            file_id: query.file_id,
                            kind: LinkKind::Inter,
                            class: PairClass::of(pa.decoy, pb.decoy),
                            alpha: PeptideIx(alpha),
                            beta: Some(PeptideIx(beta)),
                            alpha_site: s_a as u16,
                            beta_site: s_b as u16,
                            intra_protein: pa.proteins.iter().any(|p| pb.proteins.contains(p)),
                            charge,
                            precursor,
                            rt: query.scan_start_time,
                            expmass: mass,
                            calcmass: calc,
                            precursor_ppm: ppm_delta(mass, iso, calc),
                            isotope_error: iso as f32 * NEUTRON,
                            hyperscore: n_a.combine(&n_b).score(sc.score_type),
                            alpha_score: sc_a,
                            beta_score: sc_b,
                            alpha_matched: n_a.matched(),
                            beta_matched: n_b.matched(),
                            stub_peaks: 2 + stubs_of_b(pb.monoisotopic),
                            ..Default::default()
                        };
                        match replace {
                            Some(i) => found[i] = csm,
                            None => {
                                seen.insert(key, found.len());
                                found.push(csm);
                            }
                        }
                    }
                }
                }
            }
        }
        self.finalize(query, found, pairs_scored)
    }
}

/// `delta_next` of the first `keep` of a spectrum's candidates, `sorted` best
/// first by hyperscore: each one's lead over the next candidate that is
/// another crosslink (other peptides or link sites, [`link_key`]). The same
/// crosslink at another precursor or charge is no alternative to it. With
/// none, the lead is the hyperscore itself. Taken from every candidate, so
/// that it means the same whatever `report_psms` keeps (up to v2.0.0 it was
/// taken after the cut, and with one match per spectrum, the default, it was
/// the hyperscore).
fn leads_over_next(sorted: &[CrosslinkMatch], keep: usize) -> Vec<f64> {
    sorted
        .iter()
        .take(keep)
        .enumerate()
        .map(|(i, m)| {
            let key = link_key(m);
            let next = sorted[i + 1..].iter().find(|o| link_key(o) != key).map_or(0.0, |o| o.hyperscore);
            m.hyperscore - next
        })
        .collect()
}

/// One spectrum's matches with the light and with the heavy form of an
/// isotope-labelled linker (`heavy_linker`; each list best first, as
/// [`CrosslinkScorer::score`] returns them; the heavy ones are marked
/// `linker_label` 1 here): merged best first, at most `keep`, ranks renumbered.
/// A match's lead over the next candidate (`delta_next`) counts the other
/// form's best match too: as an alternative when it is another crosslink, and
/// through its own lead when it is the same one in the other form (both
/// precursors in the isolation window), which is no alternative.
pub fn merge_linker_forms(light: Vec<CrosslinkMatch>, mut heavy: Vec<CrosslinkMatch>, keep: usize) -> Vec<CrosslinkMatch> {
    for m in &mut heavy {
        m.linker_label = 1;
    }
    let best = |list: &[CrosslinkMatch]| list.first().map(|m| (link_key(m), m.hyperscore, m.hyperscore - m.delta_next));
    let (best_light, best_heavy) = (best(&light), best(&heavy));
    let mut all: Vec<CrosslinkMatch> = light.into_iter().chain(heavy).collect();
    for m in &mut all {
        let other = if m.linker_label == 0 { &best_heavy } else { &best_light };
        if let Some((key, score, next_of_other)) = other {
            let own_next = m.hyperscore - m.delta_next;
            let alternative = if *key != link_key(m) { *score } else { *next_of_other };
            m.delta_next = m.hyperscore - own_next.max(alternative);
        }
    }
    all.sort_by(|a, b| b.hyperscore.total_cmp(&a.hyperscore));
    all.truncate(keep.max(1));
    for (i, m) in all.iter_mut().enumerate() {
        m.rank = i as u32 + 1;
    }
    all
}

/// A pair's partner evidence ([`CrosslinkMatch::partners`] and the
/// `partner_` fields after it)
#[derive(Clone, Copy, Debug, PartialEq)]
struct PartnerStats {
    partners: u32,
    margin: f32,
    mean: f32,
    sd: f32,
}

impl PartnerStats {
    /// Not a pair
    const NONE: PartnerStats = PartnerStats { partners: 0, margin: f32::NAN, mean: f32::NAN, sd: f32::NAN };
}

/// The partner evidence of the first `keep` of a spectrum's candidates
/// (`sorted` best first): for each two-peptide match, the other partners of
/// its `alpha` (the better-supported chain) among all the candidates, either
/// chain order, any precursor hypothesis, each by its best chain score.
fn partner_stats(sorted: &[CrosslinkMatch], keep: usize) -> Vec<PartnerStats> {
    sorted
        .iter()
        .take(keep)
        .map(|m| {
            let (LinkKind::Inter, Some(beta)) = (m.kind, m.beta) else {
                return PartnerStats::NONE;
            };
            let mut others: HashMap<u32, f64> = HashMap::new();
            for o in sorted {
                let (LinkKind::Inter, Some(ob)) = (o.kind, o.beta) else { continue };
                let (partner, score) = if o.alpha == m.alpha {
                    (ob, o.beta_score)
                } else if ob == m.alpha {
                    (o.alpha, o.alpha_score)
                } else {
                    continue;
                };
                if partner != beta {
                    let best = others.entry(partner.0).or_insert(f64::NEG_INFINITY);
                    *best = best.max(score);
                }
            }
            let n = others.len();
            if n == 0 {
                return PartnerStats { partners: 1, ..PartnerStats::NONE };
            }
            let next = others.values().copied().fold(f64::NEG_INFINITY, f64::max);
            let mean = others.values().sum::<f64>() / n as f64;
            let sd = if n < 2 {
                f64::NAN
            } else {
                (others.values().map(|s| (s - mean).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
            };
            PartnerStats { partners: n as u32 + 1, margin: (m.beta_score - next) as f32, mean: mean as f32, sd: sd as f32 }
        })
        .collect()
}

/// Candidate *neutral* masses for every peak, sorted ascending.
///
/// Deisotoped peaks with an assigned charge already hold a neutral mass. Peaks
/// without one are stored on a z=1 scale, so (for multiply charged stub-peptide
/// ions) every charge up to `max_charge` is a hypothesis.
fn neutral_candidates(query: &ProcessedSpectrum, max_charge: u8) -> Vec<f32> {
    let mut out = Vec::with_capacity(query.masses.len() * max_charge as usize);
    for (idx, &mass) in query.masses.iter().enumerate() {
        match query.charges.get(idx).copied().unwrap_or(1) {
            z if z > 1 => out.push(mass),
            _ => out.extend((1..=max_charge).map(|z| mass * z as f32)),
        }
    }
    out.sort_by(f32::total_cmp);
    out
}

/// Most peptides (targets and decoys) the `auto` backend searches on a GPU.
///
/// The GPU scores every peptide against every spectrum, so its time grows
/// with the database: on the Cas9 library with human entrapment proteins
/// (RTX 3080 Ti, 16 CPU threads) it took 35 s per million peptides against the
/// `cpu` backend's 21 s, and the `cpu` backend was faster from about 300,000
/// peptides (some 700 proteins). Larger databases also made the GPU's 1% lists
/// less reliable: it proposes many more random candidates, and 9 of the 181
/// matches it accepted at 1% were false, against none of the `cpu` backend's
/// 140 (see CROSSLINKING.md, "Choosing a backend").
pub const AUTO_GPU_MAX_PEPTIDES: usize = 250_000;

/// Whether the `auto` backend takes the GPU for a database of `peptides`
pub fn auto_takes_gpu(peptides: usize) -> bool {
    peptides <= AUTO_GPU_MAX_PEPTIDES
}

/// Build the chain kernel for the configured backend.
///
/// `Ok(None)` means "use the seed/partner algorithm" (the `cpu` backend, any
/// MS-cleavable reagent, `auto` with a database too large for the GPU to be
/// the faster, or `auto` without a usable GPU).
pub fn make_kernel(
    settings: &CrosslinkSettings,
    db: &crate::database::IndexedDatabase,
) -> Result<Option<Box<dyn ChainKernel>>, String> {
    use crate::crosslink_kernel::{CpuKernel, IonTable};
    if settings.is_cleavable() {
        if settings.backend != Backend::Cpu {
            log::info!(
                "crosslink backend `{:?}` does not apply to MS-cleavable reagents; \
                 using the CPU doublet search",
                settings.backend
            );
        }
        return Ok(None);
    }
    if settings.is_disulfide() && settings.disulfide_etd {
        if settings.backend != Backend::Cpu {
            log::info!(
                "crosslink backend `{:?}` does not apply to the ETD disulfide search (disulfide_etd); \
                 using the CPU search of the released peptides",
                settings.backend
            );
        }
        return Ok(None);
    }
    let table = || IonTable::build(db, |p| settings.link_sites(p));
    match settings.backend {
        Backend::Cpu => Ok(None),
        Backend::Reflect => {
            let table = table();
            log::info!("crosslink backend: reflect (cpu), ion table {} MB", table.bytes() >> 20);
            Ok(Some(Box::new(CpuKernel::new(table))))
        }
        Backend::Gpu | Backend::Auto => {
            let explicit = settings.backend == Backend::Gpu;
            let peptides = db.peptides.len();
            if !auto_takes_gpu(peptides) {
                if !explicit {
                    log::info!(
                        "crosslink backend auto: {peptides} peptides, more than the {AUTO_GPU_MAX_PEPTIDES} up to \
                         which the GPU is the faster; using the cpu backend (set \"backend\": \"gpu\" to search on \
                         the GPU anyway)"
                    );
                    return Ok(None);
                }
                log::info!(
                    "crosslink backend gpu: {peptides} peptides; above {AUTO_GPU_MAX_PEPTIDES} the cpu backend \
                     was the faster in our tests, and its 1% FDR lists the more reliable (CROSSLINKING.md, \
                     Choosing a backend)"
                );
            }
            #[cfg(feature = "gpu")]
            {
                let device = settings.gpu_device.as_deref();
                match crate::crosslink_gpu::GpuKernel::new(table(), explicit, device) {
                    Ok(k) => return Ok(Some(Box::new(k))),
                    Err(e) if explicit => return Err(format!("crosslink backend `gpu`: {e}")),
                    // `auto` with a GPU this computer lacks: its best GPU instead
                    Err(e) if device.is_some() => {
                        log::warn!("{e}; the auto backend takes the GPU the driver ranks fastest");
                        match crate::crosslink_gpu::GpuKernel::new(table(), false, None) {
                            Ok(k) => return Ok(Some(Box::new(k))),
                            Err(e) => log::info!("no usable GPU ({e}); using the cpu backend"),
                        }
                    }
                    Err(e) => log::info!("no usable GPU ({e}); using the cpu backend"),
                }
            }
            #[cfg(not(feature = "gpu"))]
            {
                if explicit {
                    return Err("crosslink backend `gpu` requires building Sage with \
                                `--features gpu`"
                        .into());
                }
                log::info!("built without the `gpu` feature; using the cpu backend");
            }
            Ok(None)
        }
    }
}

fn ppm_delta(observed: f32, isotope_error: i8, calculated: f32) -> f32 {
    let observed = observed - isotope_error as f32 * NEUTRON;
    (observed - calculated) * 2E6 / (observed + calculated)
}

// ---------------------------------------------------------------------------
// FDR
// ---------------------------------------------------------------------------

/// What a crosslink-spectrum match is ranked by for its FDR.
///
/// A pair is as good as its weaker peptide: the smaller of the two peptides'
/// own scores. The joint hyperscore lets one long, well-matched peptide carry
/// a partner matched by chance, and such pairs then outrank true ones (as do
/// MS Annika, pLink and Kojak, which all rank by the weaker peptide).
/// Loop-links and multivalent species keep their hyperscore. With
/// `diagnostic_scoring`, the bonus of the crosslinker's diagnostic ions found
/// in the spectrum is added (`diagnostic_bonus`). Pairs add the partner's
/// evidence (`partner_bonus`) when the FDR ranks them by it (see
/// [`assign_q_values`]).
pub fn rank_score(m: &CrosslinkMatch) -> f64 {
    let score = match (m.kind, m.beta) {
        (LinkKind::Inter, Some(_)) => m.alpha_score.min(m.beta_score) + m.partner_bonus as f64,
        _ => m.hyperscore,
    };
    score + m.diagnostic_bonus as f64
}

/// The partner's evidence of a pair, what it adds to [`rank_score`] when the
/// FDR ranks the pairs by it ([`CrosslinkMatch::partner_bonus`]):
///
/// * its `partner_margin`, at most [`PARTNER_MARGIN_CAP`]; the cap itself
///   when the spectrum holds no other partner of its `alpha`;
/// * [`PARTNER_STUB_PEAK`] for each stub peak of the partner (MS-cleavable
///   linkers: `stub_peaks` beyond the two of the doublet).
///
/// In a search against a whole proteome most false pairs have one right
/// peptide and a wrong partner. A wrong partner seldom leads the spectrum's
/// other partners of that peptide by much, and seldom shows stub peaks of its
/// own. On the ribosome library of Matzinger et al. 2022 mixed 1:5 with HEK
/// peptides and searched against 20,334 proteins, the accepted pairs' partner
/// margin was 23.9 (median) against the decoys' 0.9.
///
/// 0 for loop-links, multivalent species and pairs whose partners were not
/// counted (`partners` 0).
pub fn partner_terms(m: &CrosslinkMatch) -> f32 {
    match (m.kind, m.beta) {
        (LinkKind::Inter, Some(_)) if m.partners > 0 => {
            let margin = if m.partner_margin.is_nan() {
                PARTNER_MARGIN_CAP
            } else {
                m.partner_margin.min(PARTNER_MARGIN_CAP)
            };
            margin + PARTNER_STUB_PEAK * m.stub_peaks.saturating_sub(2) as f32
        }
        _ => 0.0,
    }
}

/// The most a pair's partner margin adds in [`partner_terms`], and what a
/// pair with no other partner gets. A partner that leads by 20 is as certain
/// as a partner gets; a larger lead must not carry a weak peptide.
pub const PARTNER_MARGIN_CAP: f32 = 20.0;

/// What each stub peak of the partner adds in [`partner_terms`]. On the whole
/// proteome (above), 49% of the correct matches whose weaker peptide scored
/// 30-45 showed the partner's stub peaks, and 3.4% of the decoys.
pub const PARTNER_STUB_PEAK: f32 = 3.0;

/// q-values for items sorted by score (best first).
///
/// Inter-peptide links: a false target pair is estimated by each target-decoy
/// pair, `TD / TT`, and never fewer than the decoy-decoy pairs. The classic
/// `(TD - DD) / TT` (Walzthoeni et al., Nat. Methods 2012) assumes the two
/// peptides of a false pair are wrong independently. They are not when pairs
/// are ranked by their weaker peptide: two peptides that share fragments
/// (overlapping, or one twice) match by chance together, and are both targets
/// or both decoys. `TD - DD` is then a lower bound and `TD + DD` an upper
/// one; against the precursor mass errors of real data `TD - DD` let through
/// about three times the nominal rate, `TD` the nominal rate.
///
/// Loop-links are single peptides: `(decoys + 1) / targets`. Their group is
/// small, and with `decoys / targets` the targets ranked above every decoy get
/// a q-value of 0 however few they are. The `+ 1` (as in the knockoff+ of
/// Barber & Candès, Ann. Stat. 2015, which it makes a bound on the FDR) asks
/// for at least 100 targets above the first decoy before a loop-link passes at
/// 1%. On two synthetic DSSO libraries, whose peptides have one linkable
/// lysine each so that every loop-link is false, `decoys / targets` let 10 and
/// 5 loop-links through at 1% with q 0. Pairs keep their estimate: their
/// groups are large, the estimate held there, and a `+ 1` cost one library a
/// sixth of its unique crosslinks for three fewer false ones.
///
/// Pairs of one peptide twice ([`Overlap::Identical`]) have a group of their
/// own (see [`fdr_group`]) and the pairs' estimate. A chance match of one is a
/// single wrong peptide, both targets or both decoys, so `max(TD, DD)` is its
/// decoy-decoy count. Their own `+ 1` (v1.9.12 to v2.0.0) held every one of
/// them back in a library where they are true; what keeps the false ones out
/// is that their crosslinks need two CSMs (see [`assign_q_values`]).
fn q_from_sorted(classes: &[PairClass], single: bool) -> Vec<f32> {
    let (mut tt, mut td, mut dd) = (0f64, 0f64, 0f64);
    let mut q = Vec::with_capacity(classes.len());
    for class in classes {
        match class {
            PairClass::TT => tt += 1.0,
            PairClass::TD => td += 1.0,
            PairClass::DD => dd += 1.0,
        }
        let false_hits = if single { td + dd + 1.0 } else { td.max(dd) };
        q.push((false_hits / tt.max(1.0)).clamp(0.0, 1.0) as f32);
    }
    // q-values are monotone: the best FDR at which a hit would be accepted
    let mut running = 1.0f32;
    for v in q.iter_mut().rev() {
        running = running.min(*v);
        *v = running;
    }
    q
}

/// q-values of multivalent species sorted by score (best first), from
/// `(any decoy peptide, number of distinct peptides)` of each.
///
/// A random species of `n` distinct peptides is all-target with chance
/// `1 / 2^n`, so each species with a decoy stands for `1 / (2^n - 1)` false
/// targets. For pairs that is `(TD + DD) / 3`, which `TD - DD` also estimates;
/// unlike `N1 - N2 + …` it never turns negative, and copies of one peptide
/// (`a2a`: one distinct peptide, decoy or not) count like a single peptide.
fn q_multivalent(species: &[(bool, u8)]) -> Vec<f32> {
    let (mut targets, mut false_hits) = (0f64, 0f64);
    let mut q = Vec::with_capacity(species.len());
    for &(decoy, distinct) in species {
        if decoy {
            false_hits += 1.0 / ((1u32 << distinct.clamp(1, 16)) - 1) as f64;
        } else {
            targets += 1.0;
        }
        q.push((false_hits / targets.max(1.0)).clamp(0.0, 1.0) as f32);
    }
    let mut running = 1.0f32;
    for v in q.iter_mut().rev() {
        running = running.min(*v);
        *v = running;
    }
    q
}

/// FDR groups: loop-links, intra-protein links, inter-protein links,
/// multivalent species and pairs of one peptide twice. Intra-protein links
/// are far more likely to be true than inter-protein links, so pooling them
/// would hide inter-protein false positives (Fischer & Rappsilber, Anal.
/// Chem. 2017). Pairs of one peptide twice are far more often false than the
/// other intra-protein pairs in a lysate, and among them their decoy-decoy
/// pairs set the threshold for all (see [`assign_q_values`]).
///
/// Matches of precursors without a recorded charge form the same five groups
/// of their own. Each such spectrum is searched at every charge of
/// `precursor_charge` and keeps its best match; the higher charges mean
/// larger masses, longer peptides and higher scores by chance, so pooled with
/// the others these matches would set the score threshold for all.
fn fdr_group(m: &CrosslinkMatch) -> usize {
    let kind = match (m.kind, m.intra_protein) {
        (LinkKind::Loop, _) => LOOP_LINKS,
        (LinkKind::Inter, _) if m.overlap == Overlap::Identical => IDENTICAL_PAIRS,
        (LinkKind::Inter, true) => INTRA_PROTEIN,
        (LinkKind::Inter, false) => INTER_PROTEIN,
        (LinkKind::Multi, _) => MULTIVALENT,
    };
    kind + if m.charge_guessed { FDR_KINDS } else { 0 }
}

/// The [`fdr_group`]s of recorded charges (guessed ones: + [`FDR_KINDS`])
const LOOP_LINKS: usize = 0;
const INTRA_PROTEIN: usize = 1;
const INTER_PROTEIN: usize = 2;
const MULTIVALENT: usize = 3;
const IDENTICAL_PAIRS: usize = 4;
/// Kinds of match with an FDR of their own (see [`fdr_group`])
const FDR_KINDS: usize = 5;

/// Canonical identity of a unique crosslink (peptide pair + link sites),
/// independent of which chain is called alpha; multivalent species add a
/// hash of all their peptides and links. `crosslink_q` is per key.
pub fn link_key(m: &CrosslinkMatch) -> (u32, u16, u32, u16, u64) {
    if let Some(s) = &m.species {
        use std::hash::{Hash, Hasher};
        // links by (peptide, residue) at both ends, ends and links in order
        let mut links: Vec<((u32, u16), (u32, u16))> = s
            .links
            .iter()
            .map(|&(a, sa, b, sb)| {
                let x = (s.peptides[a as usize].0, sa);
                let y = (s.peptides[b as usize].0, sb);
                if x <= y { (x, y) } else { (y, x) }
            })
            .collect();
        links.sort_unstable();
        let mut h = std::collections::hash_map::DefaultHasher::new();
        links.hash(&mut h);
        return (u32::MAX, 0, u32::MAX, 0, h.finish());
    }
    match m.beta {
        None => (m.alpha.0, m.alpha_site, u32::MAX, m.beta_site, 0),
        Some(b) => {
            let x = (m.alpha.0, m.alpha_site);
            let y = (b.0, m.beta_site);
            let (lo, hi) = if x <= y { (x, y) } else { (y, x) };
            (lo.0, lo.1, hi.0, hi.1, 0)
        }
    }
}

/// Assign `spectrum_q` (per CSM) and `crosslink_q` (per unique peptide pair +
/// sites), separately within each FDR group. CSMs are ranked by
/// [`rank_score`], crosslinks by their best CSM's and the CSMs they have:
///
/// * **Rank 1 only.** Only each spectrum's best match takes part; the others
///   (`report_psms` above 1) get q-values of 1. Up to v2.0.0 a spectrum's
///   lower-ranked candidates, mostly chance matches, counted as targets and
///   decoys: on a synthetic DSSO library, keeping 10 per spectrum took the
///   unique crosslinks at 1% from 651 to 445.
/// * **A crosslink's CSMs count.** Two different peptides rank by their best
///   CSM's [`rank_score`] plus [`CSM_SUPPORT`] x ln(their CSMs in the group).
///   A false crosslink usually rests on one CSM, a true one on several, and a
///   decoy crosslink seldom has two. On the ribosome library of Matzinger et
///   al. 2022 (PXD029252), searched as 11 runs with the answer known (three
///   replicates, the library mixed 1:5 with HEK peptides directly and after
///   SEC, 171 to 20,334 proteins), the accepted single-CSM crosslinks were
///   4-30% false and the others 0-1.4%. With the rule below, the unique
///   residue pairs at 1% went from 5,913 to 6,478 (true FDR 1.84% to 2.10%),
///   and with all 20,334 proteins from 250 to 310 (the 1:5 mix) and from 408
///   to 565 (its SEC fractions). On HEK293T BS3 runs searched with a shuffled
///   twin of every protein (entrapment), they stayed within 4 crosslinks of
///   what they were, at the same false share.
/// * **Which CSMs count is chosen by the data** ([`CsmSupport`]): all of a
///   crosslink's CSMs, unless counting only those at 1% CSM FDR passes at
///   least 10% more unique crosslinks at 1% ([`CONFIDENT_MARGIN`]). In one
///   run a crosslink's weak CSMs are evidence, decoy crosslinks seldom having
///   two. Across many runs of one sample they need not be: in 21 timsTOF runs
///   of RNA Pol II (DSSO, shuffled twins), decoys of species seen run after
///   run (one peptide right, a decoy partner) gathered up to 18 weak CSMs,
///   and counting them all took the unique crosslinks at 1% from 367 to 206.
///   Counting only the CSMs at 1% gives 370 there, but in single runs it
///   gives back part of the gain (the ribosome library's 11 runs: 6,542 ->
///   6,337). Of 23 searches with a known answer or shuffled twins (the 17 of
///   the ribosome library's benchmark, the Cas9 library of Beveridge et al.
///   2020, two of the BS3 entrapment, two PhoX searches and Pol II) only Pol
///   II switched; the others gave what they did.
/// * **The partner's evidence ranks the pairs where it helps** ([`PairScore`]).
///   The whole FDR runs twice: the pairs ranked by their weaker peptide, and
///   with their partner's evidence added ([`partner_terms`], in
///   `partner_bonus`). The evidence stays when it accepts at least 10% more
///   unique two-peptide crosslinks at 1% ([`PARTNER_LEAD`]). Against a whole
///   proteome it tells a right peptide's wrong partner from the right one: the
///   ribosome library mixed 1:5 with HEK peptides gave 428 unique residue
///   pairs at 1% (1.9% false) rather than 316 (1.3%) against 20,334
///   proteins, and 491 (2.6%) rather than 420 (3.6%) against 5,171. In small
///   searches it separates too, but the target-decoy estimate turns
///   optimistic (the Cas9 library of Beveridge et al. 2020: 209 at a true FDR
///   of 4.8% rather than 193 at 1.6%), and it cost a HeLa PhoX lysate 46% of
///   its two-peptide crosslinks and RNA Pol II 25%. Of 16 searches with a
///   known answer or shuffled twins, the four against 5,171 or 20,334
///   proteins switched (13-38% more); the others did not (at most 7.6% more).
/// * **Pairs of one peptide twice need [`MIN_IDENTICAL_CSMS`] CSMs** for their
///   crosslink to pass; with fewer, its `crosslink_q` is 1. With the `+ 1` of
///   their group (v1.9.12 to v2.0.0) none passed in that library, where 100
///   such links can form and are true; this way 41-70 per run did, 3 of 618
///   false. In the BS3 entrapment, 13-26 per run pass at 1%, none false: the
///   false ones there had a single CSM.
///
/// Returns `(target CSMs, unique target crosslinks)` at 1% FDR, by `spectrum_q`
/// and `crosslink_q` apart. A crosslink with matches in two groups (a recorded
/// and a guessed charge) counts once, as in `crosslinks_FDRfiltered.sage.tsv`.
pub fn assign_q_values(matches: &mut [CrosslinkMatch]) -> (usize, usize) {
    let counts = crosslink_fdr(matches);
    (counts.csms, counts.unique)
}

/// [`assign_q_values`], saying which CSMs of a crosslink counted and what the
/// pairs were ranked by
pub fn crosslink_fdr(matches: &mut [CrosslinkMatch]) -> FdrCounts {
    let one_pass = |matches: &mut [CrosslinkMatch]| {
        let all = vec![true; matches.len()];
        (assign_q(matches, &all), ())
    };
    by_pair_score(matches, one_pass).0
}

/// What the FDR ranks two-peptide matches by (see [`assign_q_values`])
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PairScore {
    /// the weaker peptide's score (the only ranking up to v2.1.5)
    Weaker,
    /// the weaker peptide's score plus the partner's evidence
    /// ([`partner_terms`], in `partner_bonus`)
    Partner,
}

/// Run a whole FDR (`fdr`: one pass, or two with the precursor windows) with
/// the pairs ranked by their partner's evidence and without it. The
/// evidence stays, in `partner_bonus` and the q-values of its run, only when
/// it passes at least [`PARTNER_LEAD`] more unique two-peptide crosslinks at
/// 1% (`FdrCounts::pairs`).
fn by_pair_score<T>(matches: &mut [CrosslinkMatch], fdr: impl Fn(&mut [CrosslinkMatch]) -> (FdrCounts, T)) -> (FdrCounts, T) {
    let terms: Vec<f32> = matches.iter().map(partner_terms).collect();
    let rank_by_partner = |matches: &mut [CrosslinkMatch], on: bool| {
        for (m, &t) in matches.iter_mut().zip(&terms) {
            m.partner_bonus = if on { t } else { 0.0 };
        }
    };
    if terms.iter().all(|&t| t == 0.0) {
        // no partner evidence (no pairs, or not measured): one ranking
        rank_by_partner(matches, false);
        let (counts, extra) = fdr(matches);
        return (FdrCounts { pair_score: PairScore::Weaker, pairs_other: counts.pairs, ..counts }, extra);
    }
    rank_by_partner(matches, true);
    let (partner, partner_extra) = fdr(matches);
    let q: Vec<(f32, f32)> = matches.iter().map(|m| (m.spectrum_q, m.crosslink_q)).collect();
    rank_by_partner(matches, false);
    let (weaker, weaker_extra) = fdr(matches);
    let switch = partner.pairs > weaker.pairs && partner.pairs * PARTNER_LEAD.1 >= weaker.pairs * PARTNER_LEAD.0;
    if !switch {
        return (FdrCounts { pair_score: PairScore::Weaker, pairs_other: partner.pairs, ..weaker }, weaker_extra);
    }
    rank_by_partner(matches, true);
    for (m, &(spectrum_q, crosslink_q)) in matches.iter_mut().zip(&q) {
        m.spectrum_q = spectrum_q;
        m.crosslink_q = crosslink_q;
    }
    (FdrCounts { pair_score: PairScore::Partner, pairs_other: weaker.pairs, ..partner }, partner_extra)
}

/// Which of a crosslink's CSMs count in its rank, [`CSM_SUPPORT`] x
/// ln(CSMs); [`assign_q_values`] counts only those at 1% CSM FDR when that
/// passes at least 10% more crosslinks
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CsmSupport {
    /// every CSM of the crosslink in its FDR group (the only count of
    /// v2.1.0 to v2.1.5)
    All,
    /// only its CSMs at 1% CSM FDR (`spectrum_q`); at least one
    Confident,
}

/// What [`crosslink_fdr`] found
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FdrCounts {
    /// target CSMs at 1% FDR (`spectrum_q`)
    pub csms: usize,
    /// unique target crosslinks at 1% FDR (`crosslink_q`), each once
    pub unique: usize,
    /// which CSMs of a crosslink counted in its rank
    pub support: CsmSupport,
    /// unique target crosslinks at 1% had the other CSMs counted
    pub unique_other: usize,
    /// unique target two-peptide crosslinks with a CSM accepted at 1% (both
    /// q-values, as the log and sage-gui count them), each once: what the
    /// choice of [`PairScore`] goes by
    pub pairs: usize,
    /// what the pairs were ranked by
    pub pair_score: PairScore,
    /// `pairs` had they been ranked the other way (as `pairs` when no pair
    /// had partner evidence)
    pub pairs_other: usize,
}

/// Weight of a crosslink's CSMs in its rank: two different peptides rank by
/// their best CSM's [`rank_score`] + `CSM_SUPPORT` x ln(their CSMs). Of 3 and
/// 6 on the ribosome library (see [`assign_q_values`]), 6 gave as many
/// crosslinks at a lower true FDR (6,478 at 2.10% against 6,487 at 2.22%).
pub const CSM_SUPPORT: f64 = 6.0;

/// CSMs a crosslink of one peptide twice needs to pass (see [`assign_q_values`])
pub const MIN_IDENTICAL_CSMS: usize = 2;

/// How many more unique crosslinks at 1% counting only a crosslink's CSMs at
/// 1% CSM FDR must pass before that count replaces counting all of them, as
/// `(numerator, denominator)`: 11/10, at least 10% more. A smaller lead is
/// within the noise of the estimate, and taking the larger of two near-equal
/// counts takes the noise too: on the ribosome library's replicates searched
/// with the instrument's precursors, where the CSMs at 1% passed 1-3% more,
/// they would have taken the unique crosslinks from 579 at a true FDR of 2.25%
/// to 593 at 2.70%. Where counting all CSMs went wrong, on RNA Pol II, the
/// CSMs at 1% passed 75% more.
const CONFIDENT_MARGIN: (usize, usize) = (11, 10);

/// How many more unique two-peptide crosslinks accepted at 1% ranking the
/// pairs by their partner's evidence must give before it replaces ranking
/// them by their weaker peptide alone, as `(numerator, denominator)`: 11/10,
/// at least 10% more, as [`CONFIDENT_MARGIN`]. The count is the log's, with
/// both q-values: the evidence moves the CSM level as much as the crosslink
/// level. By `crosslink_q` alone the two searches against 5,171 proteins (see
/// [`assign_q_values`]) gained 9.6% and 10.0%, against the Cas9 library's
/// 7.9%: no threshold had room between them. With both q-values they gained
/// 13% and 19%, and the Cas9 library 7.6%.
const PARTNER_LEAD: (usize, usize) = (11, 10);

/// Fewest confident matches of a run (or of all runs) to learn its precursor
/// mass error from
const WINDOW_MIN_MATCHES: usize = 50;
/// Half-width of the window in robust standard deviations: the central 99%
const WINDOW_SIGMAS: f32 = 2.576;

/// Each run's precursor mass error, from the matches accepted at 1% FDR by a
/// first pass ([`assign_q_values`]): `file_id -> (lowest, highest)` accepted
/// error in ppm, the median +- 2.58 robust standard deviations (from the
/// median absolute deviation; at least 1 ppm). Runs with fewer than 50
/// confident matches take the window of all runs together; no window at all
/// if those are fewer than 50 too. Pairs and loop-links of recorded charge
/// count; multivalent species and guessed charges do not.
pub fn precursor_windows(matches: &[CrosslinkMatch]) -> HashMap<usize, (f32, f32)> {
    fn window(errors: &mut [f32]) -> (f32, f32) {
        errors.sort_by(f32::total_cmp);
        let median = errors[errors.len() / 2];
        let mut deviations: Vec<f32> = errors.iter().map(|e| (e - median).abs()).collect();
        deviations.sort_by(f32::total_cmp);
        let sigma = (1.4826 * deviations[deviations.len() / 2]).max(1.0);
        (median - WINDOW_SIGMAS * sigma, median + WINDOW_SIGMAS * sigma)
    }
    let mut by_file: HashMap<usize, Vec<f32>> = HashMap::new();
    let mut files: HashSet<usize> = HashSet::new();
    for m in matches {
        files.insert(m.file_id);
        let confident = m.class == PairClass::TT && m.spectrum_q <= 0.01 && m.kind != LinkKind::Multi && !m.charge_guessed;
        if confident {
            by_file.entry(m.file_id).or_default().push(m.precursor_ppm);
        }
    }
    let mut pooled: Vec<f32> = by_file.values().flatten().copied().collect();
    let everywhere = (pooled.len() >= WINDOW_MIN_MATCHES).then(|| window(&mut pooled));
    files
        .into_iter()
        .filter_map(|file| {
            let own = by_file.get_mut(&file).filter(|e| e.len() >= WINDOW_MIN_MATCHES).map(|e| window(e));
            own.or(everywhere).map(|w| (file, w))
        })
        .collect()
}

/// Residues the retention-time model counts, in this order; oxidised
/// methionine is the 21st count ([`rt_composition`])
const RT_RESIDUES: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// Counts per pair in the retention-time model: the 20 residues and
/// oxidised methionine
pub const RT_COUNTS: usize = 21;

/// Monoisotopic mass of oxidation (Unimod 35)
const OXIDATION: f32 = 15.994915;

/// Matches more than this many robust standard deviations from their pair's
/// predicted retention time keep their row with q = 1
/// ([`retention_time_check`]). In twelve searches of the ribosome and Cas9
/// libraries, 5 took 38 of 152 false crosslinks out of the lists at 1% and 3
/// of 6,887 correct ones (XNova-NN-rescoring-assessment.md, 8).
pub const RT_OUTLIER_SIGMAS: f32 = 5.0;

/// Fewest confident pairs (all runs together) to learn the retention-time
/// model from; with fewer, no match is checked
const RT_MIN_PAIRS: usize = 100;

/// Fewest confident pairs of a run for a model of its own; a run with fewer
/// uses the model of all runs together
const RT_MIN_RUN_PAIRS: usize = 60;

/// Ridge weight on the residue counts (not on the intercept): keeps the
/// model defined when a residue is missing from the confident pairs
const RT_RIDGE: f64 = 1.0;

/// Each confident pair pulls the retention-time curve ([`RtCurve`]) by at
/// most this many robust standard deviations of the linear model's errors,
/// so that one pair far off cannot bend the curve for its neighbours
const RT_CURVE_CAP: f64 = 3.0;

/// A peptide's residues as the retention-time model counts them: the 20
/// residues, oxidised methionine apart from methionine; other modifications
/// count as their residue
pub fn rt_composition(peptide: &Peptide, mods: &Modifications) -> [u8; RT_COUNTS] {
    let mut counts = [0u8; RT_COUNTS];
    for (i, &residue) in peptide.sequence.iter().enumerate() {
        let oxidised = residue == b'M'
            && peptide.modifications.get(i).is_some_and(|&m| (mods.mass(m) - OXIDATION).abs() < 0.01);
        if oxidised {
            counts[RT_COUNTS - 1] = counts[RT_COUNTS - 1].saturating_add(1);
        } else if let Some(k) = RT_RESIDUES.iter().position(|&r| r == residue) {
            counts[k] = counts[k].saturating_add(1);
        }
    }
    counts
}

/// FNV-1a, 64 bit: which half of the confident pairs a spectrum falls in for
/// the model's cross-validation
fn fnv1a(text: &str) -> u64 {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for &byte in text.as_bytes() {
        hash ^= byte as u64;
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash
}

/// The model's inputs for a match: its residue counts and 1 (the intercept)
fn rt_features(m: &CrosslinkMatch) -> [f64; RT_COUNTS + 1] {
    let mut x = [1.0; RT_COUNTS + 1];
    for (k, &count) in m.composition.iter().enumerate() {
        x[k] = count as f64;
    }
    x
}

/// Ridge regression of `rt` on [`rt_features`]: solves
/// (X'X + [`RT_RIDGE`] I') b = X'y, I' leaving out the intercept
fn rt_fit(matches: &[CrosslinkMatch], rows: &[usize]) -> [f64; RT_COUNTS + 1] {
    const N: usize = RT_COUNTS + 1;
    let mut a = [[0.0f64; N]; N];
    let mut b = [0.0f64; N];
    for &i in rows {
        let x = rt_features(&matches[i]);
        let y = matches[i].rt as f64;
        for r in 0..N {
            b[r] += x[r] * y;
            for c in 0..N {
                a[r][c] += x[r] * x[c];
            }
        }
    }
    for (k, row) in a.iter_mut().enumerate().take(RT_COUNTS) {
        row[k] += RT_RIDGE;
    }
    // Gaussian elimination with partial pivoting
    for col in 0..N {
        let pivot = (col..N).max_by(|&p, &q| a[p][col].abs().total_cmp(&a[q][col].abs())).unwrap_or(col);
        a.swap(col, pivot);
        b.swap(col, pivot);
        let d = a[col][col];
        if d.abs() < 1e-12 {
            continue;
        }
        for r in col + 1..N {
            let f = a[r][col] / d;
            if f != 0.0 {
                for c in col..N {
                    a[r][c] -= f * a[col][c];
                }
                b[r] -= f * b[col];
            }
        }
    }
    let mut coef = [0.0f64; N];
    for r in (0..N).rev() {
        let mut s = b[r];
        for c in r + 1..N {
            s -= a[r][c] * coef[c];
        }
        coef[r] = if a[r][r].abs() < 1e-12 { 0.0 } else { s / a[r][r] };
    }
    coef
}

fn rt_predict(coef: &[f64; RT_COUNTS + 1], m: &CrosslinkMatch) -> f64 {
    rt_features(m).iter().zip(coef).map(|(x, c)| x * c).sum()
}

/// The median, as the mean of the two middle values when their number is even
fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let n = values.len();
    if n % 2 == 1 {
        values[n / 2]
    } else {
        (values[n / 2 - 1] + values[n / 2]) / 2.0
    }
}

/// 1.4826 x the median absolute deviation from the median: the robust
/// standard deviation of `errors` (at least 0.001)
fn robust_sd(errors: &[f64]) -> f64 {
    let mut errors = errors.to_vec();
    let centre = median(&mut errors);
    let mut deviations: Vec<f64> = errors.iter().map(|e| (e - centre).abs()).collect();
    (1.4826 * median(&mut deviations)).max(1e-3)
}

/// The retention time as a non-decreasing function of the linear model's
/// prediction (isotonic regression): the residues do not add up linearly
/// over the whole gradient, and the longest pairs elute earlier than their
/// sum says. Points of equal prediction are pooled first, then adjacent
/// blocks whose means decrease; the curve joins the blocks' means with
/// straight lines and is flat beyond the first and last.
#[derive(Clone, Debug, Default)]
struct RtCurve {
    /// the blocks' mean predictions (increasing) and mean retention times
    centres: Vec<f64>,
    values: Vec<f64>,
}

impl RtCurve {
    fn fit(mut points: Vec<(f64, f64)>) -> RtCurve {
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        // (sum of predictions, sum of retention times, points)
        let mut blocks: Vec<(f64, f64, f64)> = Vec::with_capacity(points.len());
        let mut i = 0;
        while i < points.len() {
            let (mut j, mut sp, mut sy) = (i, 0.0, 0.0);
            while j < points.len() && points[j].0 == points[i].0 {
                sp += points[j].0;
                sy += points[j].1;
                j += 1;
            }
            blocks.push((sp, sy, (j - i) as f64));
            while blocks.len() > 1 {
                let (a, b) = (blocks[blocks.len() - 2], blocks[blocks.len() - 1]);
                if a.1 / a.2 <= b.1 / b.2 {
                    break;
                }
                blocks.pop();
                *blocks.last_mut().expect("two blocks") = (a.0 + b.0, a.1 + b.1, a.2 + b.2);
            }
            i = j;
        }
        RtCurve { centres: blocks.iter().map(|b| b.0 / b.2).collect(), values: blocks.iter().map(|b| b.1 / b.2).collect() }
    }

    fn at(&self, x: f64) -> f64 {
        let n = self.centres.len();
        if n == 0 {
            return x;
        }
        if x <= self.centres[0] {
            return self.values[0];
        }
        if x >= self.centres[n - 1] {
            return self.values[n - 1];
        }
        // the first centre above x: 1 <= j <= n - 1
        let j = self.centres.partition_point(|&c| c <= x);
        let (x0, x1, y0, y1) = (self.centres[j - 1], self.centres[j], self.values[j - 1], self.values[j]);
        y0 + (y1 - y0) / (x1 - x0) * (x - x0)
    }
}

/// A retention-time model fitted on some confident pairs
struct RtFit {
    /// the linear model fitted on all of them
    full: [f64; RT_COUNTS + 1],
    /// the curve on the linear prediction, learned from all of them
    curve: RtCurve,
    /// each of them predicted by the linear model and the curve of the other
    /// half
    cross_validated: HashMap<usize, f64>,
    /// robust standard deviation of the cross-validated errors
    sigma: f64,
    /// correlation of the cross-validated predictions with the retention times
    r: f64,
}

/// Fit on `train` (indices of confident pairs), two halves by a hash of the
/// spectrum id, each predicted by the model of the other: the linear model
/// of the residues, then the curve ([`RtCurve`]) of the retention time on its
/// cross-validated predictions, each pair pulling the curve by at most
/// [`RT_CURVE_CAP`] robust standard deviations of the linear model's errors.
///
/// The curve that predicts a half is learned from the other half's points.
/// Learned from in-sample predictions instead (the linear model and the
/// curve of one half together), it was too close to small runs: a robust sd
/// of 0.56 min against 1.12 in one of RNA Pol II's runs, and two of Pol II's
/// crosslinks set aside (XNova-NN-rescoring-assessment.md, 8).
fn rt_model(matches: &[CrosslinkMatch], train: &[usize]) -> RtFit {
    let full = rt_fit(matches, train);
    let halves: [Vec<usize>; 2] = [0u64, 1].map(|h| train.iter().copied().filter(|&i| fnv1a(&matches[i].spec_id) & 1 == h).collect());
    let mut linear = HashMap::with_capacity(train.len());
    for k in 0..2 {
        let other = &halves[1 - k];
        let coef = if other.len() > RT_COUNTS + 1 { rt_fit(matches, other) } else { full };
        for &i in &halves[k] {
            linear.insert(i, rt_predict(&coef, &matches[i]));
        }
    }
    let errors: Vec<f64> = train.iter().map(|&i| matches[i].rt as f64 - linear[&i]).collect();
    let cap = RT_CURVE_CAP * robust_sd(&errors);
    let points = |rows: &[usize]| -> Vec<(f64, f64)> {
        rows.iter()
            .map(|&i| {
                let p = linear[&i];
                (p, p + (matches[i].rt as f64 - p).clamp(-cap, cap))
            })
            .collect()
    };
    let curve = RtCurve::fit(points(train));
    let mut cross_validated = HashMap::with_capacity(train.len());
    for k in 0..2 {
        let other = &halves[1 - k];
        let theirs = if other.is_empty() { curve.clone() } else { RtCurve::fit(points(other)) };
        for &i in &halves[k] {
            cross_validated.insert(i, theirs.at(linear[&i]));
        }
    }
    let errors: Vec<f64> = train.iter().map(|&i| matches[i].rt as f64 - cross_validated[&i]).collect();
    let sigma = robust_sd(&errors);
    let (ys, ps): (Vec<f64>, Vec<f64>) = train.iter().map(|&i| (matches[i].rt as f64, cross_validated[&i])).unzip();
    RtFit { full, curve, cross_validated, sigma, r: pearson(&ys, &ps) }
}

fn pearson(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    if x.len() < 3 {
        return f64::NAN;
    }
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for (a, b) in x.iter().zip(y) {
        sxy += (a - mx) * (b - my);
        sxx += (a - mx) * (a - mx);
        syy += (b - my) * (b - my);
    }
    sxy / (sxx * syy).sqrt()
}

/// What [`retention_time_check`] did
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RtCheck {
    /// confident pairs the model was learned from (all runs)
    pub pairs: usize,
    /// runs, and those with enough confident pairs for a model of their own
    pub runs: usize,
    pub own_models: usize,
    /// robust standard deviation of the runs' cross-validated errors (lowest,
    /// highest), in the units of `rt`
    pub sigma: (f64, f64),
    /// correlation of the cross-validated predictions with the retention
    /// times (lowest, highest over the models used)
    pub r: (f64, f64),
    /// target matches at 1% (both q-values) that were more than
    /// [`RT_OUTLIER_SIGMAS`] off, and the unique crosslinks that left the
    /// 1% list with them
    pub outliers: usize,
    pub unique_lost: usize,
}

/// Check each two-peptide match's retention time against a model of the
/// pair's retention time, after the q-values are assigned.
///
/// * **The model** is a ridge regression of the retention time on the
///   residues of both peptides ([`rt_composition`]), then a monotone curve of
///   the retention time on its prediction ([`RtCurve`]: the residues do not
///   add up linearly, and the longest pairs elute earlier than their sum
///   says), learned per run from the target pairs accepted at 1% (both
///   q-values); a run with fewer than [`RT_MIN_RUN_PAIRS`] uses the model of
///   all runs together. Each confident pair is predicted by the model and
///   curve of the other half of them (two halves by spectrum), so none is
///   predicted by a model it trained. With fewer than [`RT_MIN_PAIRS`]
///   confident pairs nothing is checked.
/// * **Every two-peptide match**, targets and decoys, gets `rt_predicted` and
///   `rt_error` (in robust standard deviations of the run's confident pairs).
/// * **A match more than [`RT_OUTLIER_SIGMAS`] off** keeps its row with
///   `spectrum_q` and `crosslink_q` of 1. The other matches' q-values stay as
///   they were: removing matches from the accepted lists cannot make the
///   estimate of their FDR optimistic.
///
/// Why only a check: as a score term, the retention time separated true from
/// false pairs in the ribosome library (the most a cutoff that knows the
/// answer keeps at a true 1% rose 5%) but made the target-decoy estimate
/// optimistic: false pairs near the threshold fit their predicted retention
/// time about twice as often as decoys do (they are often half right), so
/// they lost less to it than the decoys that estimate them. As a check, on
/// 16 searches with a known answer or shuffled twins, it took 25% of the
/// false crosslinks out of the libraries' lists at 1% (152 -> 114) for 3 of
/// 6,887 correct ones, and Pol II's one twin. Without the curve it took 17
/// correct ones, 14 of them pairs of two long peptides.
pub fn retention_time_check(matches: &mut [CrosslinkMatch]) -> Option<RtCheck> {
    let pairs: Vec<usize> = (0..matches.len())
        .filter(|&i| matches!((matches[i].kind, matches[i].beta), (LinkKind::Inter, Some(_))) && matches[i].rt.is_finite())
        .collect();
    let train: Vec<usize> = pairs.iter().copied().filter(|&i| matches[i].accepted(0.01)).collect();
    if train.len() < RT_MIN_PAIRS {
        return None;
    }
    let mut by_run: HashMap<usize, Vec<usize>> = HashMap::new();
    for &i in &pairs {
        by_run.entry(matches[i].file_id).or_default().push(i);
    }
    let pooled = rt_model(matches, &train);
    let mut check = RtCheck { pairs: train.len(), runs: by_run.len(), sigma: (f64::INFINITY, 0.0), r: (f64::INFINITY, f64::NEG_INFINITY), ..Default::default() };
    let mut runs: Vec<usize> = by_run.keys().copied().collect();
    runs.sort_unstable();
    let mut lost = HashSet::new();
    let mut kept = HashSet::new();
    for run in runs {
        let rows = &by_run[&run];
        let own: Vec<usize> = rows.iter().copied().filter(|&i| matches[i].accepted(0.01)).collect();
        let fitted;
        let model = if own.len() >= RT_MIN_RUN_PAIRS {
            check.own_models += 1;
            fitted = rt_model(matches, &own);
            &fitted
        } else {
            &pooled
        };
        check.sigma = (check.sigma.0.min(model.sigma), check.sigma.1.max(model.sigma));
        if model.r.is_finite() {
            check.r = (check.r.0.min(model.r), check.r.1.max(model.r));
        }
        for &i in rows {
            let predicted = model.cross_validated.get(&i).copied().unwrap_or_else(|| model.curve.at(rt_predict(&model.full, &matches[i])));
            let m = &mut matches[i];
            m.rt_predicted = predicted as f32;
            m.rt_error = ((m.rt as f64 - predicted) / model.sigma) as f32;
            if m.rt_error.abs() > RT_OUTLIER_SIGMAS {
                if m.accepted(0.01) {
                    check.outliers += 1;
                    lost.insert(link_key(m));
                }
                m.spectrum_q = 1.0;
                m.crosslink_q = 1.0;
            }
        }
    }
    for m in matches.iter().filter(|m| m.accepted(0.01)) {
        kept.insert(link_key(m));
    }
    check.unique_lost = lost.difference(&kept).count();
    Some(check)
}

/// [`assign_q_values`] in two passes: the first learns each run's precursor
/// mass error ([`precursor_windows`]), the second assigns the q-values among
/// the matches within it. Matches outside get `spectrum_q` and `crosslink_q`
/// of 1. Returns the counts at 1% FDR and the windows (empty: too few
/// confident matches to learn from, and one pass). Both passes rank the pairs
/// alike: each ranking of [`PairScore`] learns its own windows.
pub fn assign_q_values_in_window(matches: &mut [CrosslinkMatch]) -> (FdrCounts, HashMap<usize, (f32, f32)>) {
    by_pair_score(matches, two_passes)
}

/// [`assign_q_values_in_window`] with the pairs ranked as their
/// `partner_bonus` says
fn two_passes(matches: &mut [CrosslinkMatch]) -> (FdrCounts, HashMap<usize, (f32, f32)>) {
    let all = vec![true; matches.len()];
    let first = assign_q(matches, &all);
    let windows = precursor_windows(matches);
    if windows.is_empty() {
        return (first, windows);
    }
    let inside: Vec<bool> = matches
        .iter()
        .map(|m| windows.get(&m.file_id).is_none_or(|&(lo, hi)| m.precursor_ppm >= lo && m.precursor_ppm <= hi))
        .collect();
    (assign_q(matches, &inside), windows)
}

/// The q-values of the rank-1 matches marked in `include`; the others get 1
fn assign_q(matches: &mut [CrosslinkMatch], include: &[bool]) -> FdrCounts {
    let mut csm_count = 0;
    // each spectrum's best match (rank 0: not ranked by a search, as in tests)
    let counted: Vec<bool> = matches.iter().zip(include).map(|(m, &inside)| inside && m.rank <= 1).collect();
    for (m, &counts) in matches.iter_mut().zip(&counted) {
        if !counts {
            m.spectrum_q = 1.0;
            m.crosslink_q = 1.0;
        }
    }

    // CSM level: each group's matches best first, and their q-values
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::with_capacity(2 * FDR_KINDS);
    for group in 0..2 * FDR_KINDS {
        let mut idx = (0..matches.len())
            .filter(|&i| counted[i] && fdr_group(&matches[i]) == group)
            .collect::<Vec<_>>();
        idx.sort_by(|&a, &b| best_first(&matches[a], &matches[b]));
        for (&i, q) in idx.iter().zip(group_q_values(group % FDR_KINDS, &idx, matches)) {
            matches[i].spectrum_q = q;
            if q <= 0.01 && matches[i].class == PairClass::TT {
                csm_count += 1;
            }
        }
        groups.push((group, idx));
    }

    // Unique-crosslink level, counting a crosslink's CSMs both ways: only
    // those at 1% CSM FDR when that passes CONFIDENT_MARGIN more crosslinks
    let all = link_q_values(matches, &groups, CsmSupport::All);
    let confident = link_q_values(matches, &groups, CsmSupport::Confident);
    let (n_all, n_confident) = (all.passing.len(), confident.passing.len());
    let switch = n_confident > n_all && n_confident * CONFIDENT_MARGIN.1 >= n_all * CONFIDENT_MARGIN.0;
    let (links, support, unique_other) = if switch {
        (confident, CsmSupport::Confident, n_all)
    } else {
        (all, CsmSupport::All, n_confident)
    };
    for ((_, idx), link_q) in groups.iter().zip(&links.q) {
        for &i in idx {
            matches[i].crosslink_q = link_q[&link_key(&matches[i])];
        }
    }
    // two-peptide crosslinks with a CSM accepted at 1% (both q-values), as the log counts them
    let pairs: HashSet<LinkKey> = groups
        .iter()
        .filter(|(group, _)| matches!(group % FDR_KINDS, INTRA_PROTEIN | INTER_PROTEIN | IDENTICAL_PAIRS))
        .flat_map(|(_, idx)| idx)
        .filter(|&&i| matches[i].accepted(0.01))
        .map(|&i| link_key(&matches[i]))
        .collect();
    let by_partner = groups.iter().flat_map(|(_, idx)| idx).any(|&i| matches[i].partner_bonus != 0.0);
    FdrCounts {
        csms: csm_count,
        unique: links.passing.len(),
        support,
        unique_other,
        pairs: pairs.len(),
        pair_score: if by_partner { PairScore::Partner } else { PairScore::Weaker },
        pairs_other: pairs.len(),
    }
}

/// Best first: by the rank score, then the joint hyperscore
fn best_first(a: &CrosslinkMatch, b: &CrosslinkMatch) -> std::cmp::Ordering {
    rank_score(b).total_cmp(&rank_score(a)).then(b.hyperscore.total_cmp(&a.hyperscore))
}

/// q-values of a group's matches (or crosslinks) sorted best first, by the
/// estimate of its kind ([`fdr_group`] modulo [`FDR_KINDS`])
fn group_q_values(kind: usize, sorted: &[usize], matches: &[CrosslinkMatch]) -> Vec<f32> {
    if kind == MULTIVALENT {
        let species: Vec<(bool, u8)> = sorted
            .iter()
            .map(|&i| match &matches[i].species {
                Some(s) => {
                    let mut distinct = s.peptides.clone();
                    distinct.sort_unstable();
                    distinct.dedup();
                    (s.decoys > 0, distinct.len() as u8)
                }
                None => (matches[i].class != PairClass::TT, 2),
            })
            .collect();
        q_multivalent(&species)
    } else {
        let classes: Vec<PairClass> = sorted.iter().map(|&i| matches[i].class).collect();
        // single peptides: loop-links
        q_from_sorted(&classes, kind == LOOP_LINKS)
    }
}

type LinkKey = (u32, u16, u32, u16, u64);

/// What [`link_q_values`] found
struct LinkLevel {
    /// each group's crosslink q-values
    q: Vec<HashMap<LinkKey, f32>>,
    /// the target crosslinks at 1% of every group, each once
    passing: HashSet<LinkKey>,
}

/// The crosslink-level q-values of each of `groups` (its matches best first,
/// their `spectrum_q` set), a crosslink's CSMs counted as `support` says, and
/// the target crosslinks at 1% of every group, each once
fn link_q_values(matches: &[CrosslinkMatch], groups: &[(usize, Vec<usize>)], support: CsmSupport) -> LinkLevel {
    let mut passing = HashSet::new();
    let mut out = Vec::with_capacity(groups.len());
    for (group, idx) in groups {
        let kind = group % FDR_KINDS;
        // best CSM per link, its CSMs, and those of them at 1% CSM FDR
        let mut best: HashMap<LinkKey, usize> = HashMap::new();
        let mut csms: HashMap<LinkKey, (usize, usize)> = HashMap::new();
        for &i in idx {
            let key = link_key(&matches[i]);
            let n = csms.entry(key).or_default();
            n.0 += 1;
            n.1 += (matches[i].spectrum_q <= 0.01) as usize;
            best.entry(key)
                .and_modify(|j| {
                    if best_first(&matches[i], &matches[*j]).is_lt() {
                        *j = i
                    }
                })
                .or_insert(i);
        }
        let mut link_q = HashMap::new();
        // two different peptides: the best CSM's rank score + CSM_SUPPORT x ln(CSMs)
        let lifted = matches!(kind, INTRA_PROTEIN | INTER_PROTEIN);
        let mut reps: Vec<(f64, usize)> = Vec::with_capacity(best.len());
        for (key, &i) in &best {
            let (n, confident) = csms[key];
            if kind == IDENTICAL_PAIRS && n < MIN_IDENTICAL_CSMS {
                // one peptide twice, too few CSMs: cannot pass
                link_q.insert(*key, 1.0f32);
                continue;
            }
            let counted = match support {
                CsmSupport::All => n,
                CsmSupport::Confident => confident.max(1),
            };
            let bonus = if lifted { CSM_SUPPORT * (counted as f64).ln() } else { 0.0 };
            reps.push((rank_score(&matches[i]) + bonus, i));
        }
        reps.sort_by(|a, b| {
            b.0.total_cmp(&a.0)
                .then(matches[b.1].hyperscore.total_cmp(&matches[a.1].hyperscore))
                .then_with(|| link_key(&matches[a.1]).cmp(&link_key(&matches[b.1])))
        });
        let reps: Vec<usize> = reps.into_iter().map(|(_, i)| i).collect();
        for (&i, q) in reps.iter().zip(group_q_values(kind, &reps, matches)) {
            link_q.insert(link_key(&matches[i]), q);
            if q <= 0.01 && matches[i].class == PairClass::TT {
                passing.insert(link_key(&matches[i]));
            }
        }
        out.push(link_q);
    }
    LinkLevel { q: out, passing }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::database::{Builder, IndexedDatabase, Parameters};
    use crate::enzyme::Digest;
    use crate::mass::H2O;
    use crate::spectrum::Precursor;

    const DSS: f32 = 138.06808;

    fn peptide(seq: &str, protein: &str, position: Position) -> Peptide {
        Peptide::try_from(Digest {
            sequence: seq.into(),
            protein: protein.into(),
            position,
            ..Default::default()
        })
        .unwrap()
    }

    /// Deterministic pseudo-random tryptic-looking peptides
    fn distractors(n: usize) -> Vec<Peptide> {
        let alphabet = b"ADEFGHILMNPQSTVWYKR";
        let mut state = 0x2545F4914F6CDD1Du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        (0..n)
            .map(|i| {
                let len = 8 + (next() % 12) as usize;
                let mut s = (0..len)
                    .map(|_| alphabet[(next() % alphabet.len() as u64) as usize])
                    .collect::<Vec<_>>();
                s.push(b'R');
                peptide(
                    std::str::from_utf8(&s).unwrap(),
                    &format!("decoyprot{i}"),
                    Position::Internal,
                )
            })
            .collect()
    }

    fn database(targets: Vec<Peptide>) -> IndexedDatabase {
        let mut all = Vec::new();
        for t in targets {
            all.push(t.reverse());
            all.push(t);
        }
        Parameters::reorder_peptides(&mut all);
        Builder {
            fasta: Some("unused.fasta".into()),
            ..Default::default()
        }
        .make_parameters()
        .unwrap()
        .build_from_peptides(all)
    }

    fn scorer(db: &IndexedDatabase) -> Scorer<'_> {
        Scorer {
            db,
            precursor_tol: Tolerance::Ppm(-10.0, 10.0),
            fragment_tol: Tolerance::Ppm(-10.0, 10.0),
            min_matched_peaks: 4,
            min_isotope_err: 0,
            max_isotope_err: 0,
            min_precursor_charge: 2,
            max_precursor_charge: 4,
            override_precursor_charge: false,
            max_fragment_charge: None,
            chimera: false,
            report_psms: 1,
            wide_window: false,
            annotate_matches: false,
            score_type: ScoreType::SageHyperScore,
        }
    }

    /// Build an MS2 spectrum from theoretical ions (charges 1 and 2) plus noise
    fn spectrum(neutral_mass: f32, charge: u8, ions: &[(Kind, f32)]) -> ProcessedSpectrum {
        let mut peaks: Vec<(f32, f32)> = Vec::new();
        for (i, &(_, m)) in ions.iter().enumerate() {
            for z in 1..=2 {
                peaks.push((m / z as f32, 100.0 + (i % 7) as f32 * 10.0));
            }
        }
        // deterministic noise peaks
        for k in 0..60 {
            peaks.push((120.31 + k as f32 * 17.137, 15.0));
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        ProcessedSpectrum {
            level: 2,
            id: "scan=1".into(),
            precursors: vec![Precursor {
                mz: neutral_mass / charge as f32 + PROTON,
                charge: Some(charge),
                ..Default::default()
            }],
            total_ion_current: peaks.iter().map(|p| p.1).sum(),
            masses: peaks.iter().map(|p| p.0).collect(),
            intensities: peaks.iter().map(|p| p.1).collect(),
            charges: vec![1; peaks.len()],
            ..Default::default()
        }
    }

    #[test]
    fn ion_masses_are_complementary() {
        // For any link site, b_k + y_(n-k) must equal M(chain) + shift: the
        // shift is carried by exactly one of the two complementary ions.
        let pep = peptide("GLEKVSTAAMQR", "P1", Position::Internal);
        let mods = Modifications::default();
        let shift = 1234.5;
        for site in [0usize, 3, 7, 10] {
            let b = chain_ions(&pep, &mods, &[Kind::B], Link::Single { site, shift });
            let y = chain_ions(&pep, &mods, &[Kind::Y], Link::Single { site, shift });
            let n = pep.sequence.len();
            assert_eq!(b.len(), n - 1);
            for k in 1..n {
                let bk = b[k - 1].1;
                let y_comp = y[k - 1].1; // the y ion holding residues k..n
                assert!(
                    (bk + y_comp - (pep.monoisotopic + shift)).abs() < 1e-3,
                    "site {site} k {k}: {} vs {}",
                    bk + y_comp,
                    pep.monoisotopic + shift
                );
            }
        }
    }

    #[test]
    fn unshifted_ions_match_linear_series() {
        let pep = peptide("GLEKVSTAAMQR", "P1", Position::Internal);
        let mods = Modifications::default();
        // link at residue 3: b ions from idx 3 on and y ions before idx 3 carry the shift
        let shifted = chain_ions(&pep, &mods, &[Kind::B, Kind::Y], Link::Single { site: 3, shift: 500.0 });
        let linear = IonSeries::new(&pep, Kind::B, &mods)
            .chain(IonSeries::new(&pep, Kind::Y, &mods))
            .collect::<Vec<_>>();
        let n = pep.sequence.len() - 1;
        // b ions before the site (idx 0..3) and y ions after it (idx 3..) are unchanged
        for idx in 0..3 {
            assert_eq!(shifted[idx].1, linear[idx].monoisotopic_mass);
        }
        for idx in 3..n {
            assert!((shifted[n + idx].1 - linear[n + idx].monoisotopic_mass).abs() < 1e-4);
        }
        for idx in 3..n {
            assert!((shifted[idx].1 - linear[idx].monoisotopic_mass - 500.0).abs() < 1e-3);
        }
    }

    #[test]
    fn loop_link_ions_skip_the_ring() {
        let pep = peptide("AEKLMNPQSTVKGR", "P1", Position::Internal);
        let mods = Modifications::default();
        let ions = chain_ions(
            &pep,
            &mods,
            &[Kind::B],
            Link::Loop {
                first: 2,
                second: 11,
                shift: DSS,
            },
        );
        // b ions with idx in [2, 11) lie inside the ring and are unobservable
        assert_eq!(ions.len(), (pep.sequence.len() - 1) - 9);
    }

    #[test]
    fn link_site_rules() {
        let cfg = CrosslinkSettings::default();
        // internal K only; C-terminal K excluded
        let p = peptide("AKCDKEFK", "P", Position::Internal);
        assert_eq!(cfg.link_sites(&p), vec![1, 4]);
        // protein C-terminus: terminal K allowed
        let p = peptide("AKCDKEFK", "P", Position::Cterm);
        assert_eq!(cfg.link_sites(&p), vec![1, 4, 7]);
        // protein N-terminus adds the amine at residue 0
        let p = peptide("ACDEKFGR", "P", Position::Nterm);
        assert_eq!(cfg.link_sites(&p), vec![0, 4]);
        // N-terminal K isn't listed twice
        let p = peptide("KCDEKFGR", "P", Position::Nterm);
        assert_eq!(cfg.link_sites(&p), vec![0, 4]);
        // a modified lysine is blocked
        let mut p = peptide("AKCDKEFR", "P", Position::Internal);
        let mut mods = Modifications::default();
        let id = mods.insert(42.0106, None).unwrap();
        p.modifications[1] = Some(id);
        assert_eq!(cfg.link_sites(&p), vec![4]);
        // N-terminal amine disabled
        let cfg = CrosslinkSettings {
            protein_nterm: false,
            ..Default::default()
        };
        let p = peptide("ACDEKFGR", "P", Position::Nterm);
        assert_eq!(cfg.link_sites(&p), vec![4]);
    }

    #[test]
    fn settings_deserialize_and_validate() {
        let cfg: CrosslinkSettings = serde_json::from_str("{}").unwrap();
        assert_eq!(cfg, CrosslinkSettings::default());
        assert!(cfg.validate().is_ok());

        let cfg: CrosslinkSettings =
            serde_json::from_str(r#"{"mass": 96.02113, "residues": "KST"}"#).unwrap();
        assert_eq!(cfg.linker_mass(), 96.02113);
        assert!(serde_json::from_str::<CrosslinkSettings>(r#"{"typo": 1}"#).is_err());

        let bad = CrosslinkSettings {
            mass: Some(-50.0),
            ..Default::default()
        };
        assert!(bad.validate().is_err());
        // zero-length linkers remove a water
        let zero_length = CrosslinkSettings {
            mass: Some(-18.010565),
            ..Default::default()
        };
        assert!(zero_length.validate().is_ok());
    }

    fn edc() -> CrosslinkSettings {
        CrosslinkSettings {
            reagent: Some(Reagent::Edc),
            ..Default::default()
        }
    }

    /// Spectrum of `a` linked at `sa` to `b` linked at `sb` by a non-cleavable linker
    fn linked_spectrum(db: &IndexedDatabase, a: &Peptide, b: &Peptide, sa: usize, sb: usize, linker: f32) -> ProcessedSpectrum {
        let kinds = [Kind::B, Kind::Y];
        let mut ions = chain_ions(a, &db.modifications, &kinds, Link::Single { site: sa, shift: b.monoisotopic + linker });
        ions.extend(chain_ions(b, &db.modifications, &kinds, Link::Single { site: sb, shift: a.monoisotopic + linker }));
        spectrum(a.monoisotopic + b.monoisotopic + linker, 3, &ions)
    }

    /// Each reagent's diagnostic ions (Steigenberger 2019), and where the
    /// settings take them from
    #[test]
    fn reagents_bring_their_diagnostic_ions() {
        let ions = |cfg: &CrosslinkSettings| cfg.linker_ions().iter().map(|i| (i.name.clone(), i.mass)).collect::<Vec<_>>();
        let near = |list: &[(String, f32)], name: &str, mass: f32| {
            list.iter().any(|(n, m)| n == name && (m - mass).abs() < 2e-4)
        };
        // DSS/BS3 when nothing is set: M1-M3 at fixed m/z, and the pair's three
        let dss = ions(&CrosslinkSettings::default());
        for (name, mass) in [("M1", 222.1489), ("M2", 239.1754), ("M3", 305.2224), ("IM", 238.1681), ("IM-NH3", 221.1416), ("LC", 138.0681)] {
            assert!(near(&dss, name, mass), "{name} {mass}: {dss:?}");
        }
        let kinds: Vec<LinkerIonKind> = CrosslinkSettings::default().linker_ions().iter().map(|i| i.kind).collect();
        assert_eq!(kinds[..3], [LinkerIonKind::Ion; 3]);
        assert_eq!(kinds[3..], [LinkerIonKind::Partner; 3]);
        assert_eq!(CrosslinkSettings::default().marker_mz().len(), 3);
        // DSSO: the lysine immonium with each stub, and its NH3 loss
        let dsso_ions = ions(&dsso());
        for (name, mass) in [("K+alkene", 155.1179), ("K+alkene-NH3", 138.0913), ("K+thiol", 187.0900), ("K+thiol-NH3", 170.0634)] {
            assert!(near(&dsso_ions, name, mass), "{name} {mass}: {dsso_ions:?}");
        }
        // DSBU: as cations (the electron's mass taken off: 169.1335, not 169.1341)
        let dsbu = CrosslinkSettings { reagent: Some(Reagent::Dsbu), ..Default::default() };
        assert!(near(&ions(&dsbu), "K+Bu-NH3", 169.1335) && near(&ions(&dsbu), "K+BuUr-NH3", 195.1128));
        // none for zero-length reagents and a custom mass; `[]` turns them off
        assert!(ions(&edc()).is_empty());
        assert!(ions(&CrosslinkSettings { mass: Some(150.0), ..Default::default() }).is_empty());
        let off: CrosslinkSettings = serde_json::from_value(serde_json::json!({"diagnostic_ions": []})).unwrap();
        assert!(off.linker_ions().is_empty());
        // a list of one's own, with a description; scoring off unless asked
        let own: CrosslinkSettings = serde_json::from_value(serde_json::json!({
            "reagent": "bs3",
            "diagnostic_ions": [{"name": "X", "mass": 305.2224, "bonus": 2, "description": "M3"},
                                {"name": "P", "mass": 238.1681, "kind": "partner"}],
        }))
        .unwrap();
        assert!(own.validate().is_ok());
        assert!(own.diagnostic_scoring, "on unless set to false");
        // the measured bonuses: IM-NH3 of DSS/BS3 and PhoX, K+thiol-NH3 of DSSO; the rest shown only
        let bonus = |cfg: &CrosslinkSettings| {
            cfg.linker_ions().iter().filter(|i| i.bonus != 0.0).map(|i| (i.name.clone(), i.bonus)).collect::<Vec<_>>()
        };
        assert_eq!(bonus(&CrosslinkSettings::default()), [("IM-NH3".to_string(), 4.0)]);
        assert_eq!(bonus(&dsso()), [("K+thiol-NH3".to_string(), 3.0)]);
        for phox in [Reagent::Phox, Reagent::Tbdspp] {
            let cfg = CrosslinkSettings { reagent: Some(phox), ..Default::default() };
            assert_eq!(bonus(&cfg), [("IM-NH3".to_string(), 4.0)], "{phox:?}");
            assert!(near(&ions(&cfg), "IM-NH3", 293.0453), "{phox:?}: the partner + linker + lysine immonium - NH3");
        }
        assert!(bonus(&CrosslinkSettings { reagent: Some(Reagent::Dsbu), ..Default::default() }).is_empty());
        let list = own.linker_ions();
        assert_eq!((list[0].kind, list[0].bonus, list[0].description.as_str()), (LinkerIonKind::Ion, 2.0, "M3"));
        assert_eq!(list[1].kind, LinkerIonKind::Partner);
        assert_eq!(own.marker_mz(), vec![305.2224]);
        // the reagent's own list is not written back into the settings
        assert!(serde_json::to_value(CrosslinkSettings::default()).unwrap().get("diagnostic_ions").is_none());
        // unusable ions stop the search
        for bad in [
            serde_json::json!([{"name": "", "mass": 100.0}]),
            serde_json::json!([{"name": "A", "mass": 0.0}]),
            serde_json::json!((0..33).map(|i| serde_json::json!({"name": format!("D{i}"), "mass": 100.0 + i as f32})).collect::<Vec<_>>()),
        ] {
            let cfg: CrosslinkSettings = serde_json::from_value(serde_json::json!({"diagnostic_ions": bad})).unwrap();
            assert!(cfg.validate().is_err(), "{bad}");
        }
    }

    /// A match's diagnostic ions: those at a fixed m/z from the raw peaks
    /// (the spectrum's markers), the pair's from its processed peaks. Their
    /// bonus counts in the FDR score only with `diagnostic_scoring`.
    #[test]
    fn finds_diagnostic_ions_and_scores_them_when_asked() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings { diagnostic_scoring: false, ..Default::default() };
        let mut query = linked_spectrum(&db, &a, &b, 3, 9, DSS);
        let plain = CrosslinkScorer::new(&sc, &cfg).score(&query);
        assert_eq!((plain[0].diagnostic, plain[0].diagnostic_bonus), (0, 0.0));
        let base = rank_score(&plain[0]);

        // M3 among the raw peaks (the third fixed ion), and IM-NH3 of b's
        // lysine: a whole, + linker + C5H12N2 - NH3, singly charged
        query.markers = 1 << 2;
        let im = a.monoisotopic + DSS + LYSINE_IMMONIUM_NEUTRAL - AMMONIA;
        let at = query.masses.partition_point(|&m| m < im);
        query.masses.insert(at, im);
        query.intensities.insert(at, 50.0);
        query.charges.insert(at, 1);
        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        let names: Vec<String> = cfg
            .linker_ions()
            .iter()
            .enumerate()
            .filter(|(i, _)| hits[0].diagnostic & (1 << i) != 0)
            .map(|(_, ion)| ion.name.clone())
            .collect();
        assert_eq!(names, ["M3", "IM-NH3"]);
        assert_eq!(hits[0].diagnostic_bonus, 0.0, "shown, not scored");
        assert_eq!(rank_score(&hits[0]), base);

        // with scoring: their bonuses add to the FDR score; a loop-link or a
        // spectrum without them is not changed
        let mut ions = cfg.linker_ions();
        ions[2].bonus = 2.0;
        ions[4].bonus = 3.0;
        ions[5].bonus = 7.0; // LC: not found
        let scored = CrosslinkSettings { diagnostic_ions: Some(ions), diagnostic_scoring: true, ..Default::default() };
        let hits = CrosslinkScorer::new(&sc, &scored).score(&query);
        assert_eq!(hits[0].diagnostic_bonus, 5.0);
        assert!((rank_score(&hits[0]) - (base + 5.0)).abs() < 1e-9);
        let mut without = linked_spectrum(&db, &a, &b, 3, 9, DSS);
        without.markers = 0;
        assert_eq!(CrosslinkScorer::new(&sc, &scored).score(&without)[0].diagnostic_bonus, 0.0);
        let looped = CrosslinkMatch { kind: LinkKind::Loop, hyperscore: 30.0, diagnostic_bonus: 2.0, ..Default::default() };
        assert_eq!(rank_score(&looped), 32.0);
        // the defaults: scoring on, and of these two ions only IM-NH3 has a bonus (4)
        let hits = CrosslinkScorer::new(&sc, &CrosslinkSettings::default()).score(&query);
        assert_eq!(hits[0].diagnostic_bonus, 4.0);
    }

    /// TG2: an isopeptide bond from a lysine to a glutamine, with NH3
    /// released; its diagnostic ions are the K-Q immonium ion, its NH3 loss,
    /// and the two peptides the bond releases when it breaks
    #[test]
    fn transglutaminase_links_lysine_to_glutamine() {
        let cfg = CrosslinkSettings { reagent: Some(Reagent::Tg2), ..Default::default() };
        assert!(cfg.validate().is_ok());
        assert!((cfg.linker_mass() + 17.026549).abs() < 1e-4);
        assert_eq!(cfg.hetero_sites(), Some(("K".to_string(), "Q".to_string())));
        // an internal peptide: its K is site 1, its Qs site 2
        let p = peptide("AQKLQEGR", "P", Position::Internal);
        assert_eq!(cfg.link_site_roles(&p), vec![(1, SITE2), (2, SITE1), (4, SITE2)]);
        assert!(!AmineFavor::of(&cfg).any(), "no S, T or Y for the K to win against");
        assert_eq!(cfg.proforma_linker(), "Formula:H-3N-1");
        let ions = cfg.linker_ions();
        let mass = |name: &str| ions.iter().find(|i| i.name == name).map(|i| (i.mass, i.kind)).unwrap();
        assert!((mass("KQ").0 - 212.13935).abs() < 2e-4 && mass("KQ").1 == LinkerIonKind::Ion);
        assert!((mass("KQ-NH3").0 - 195.11280).abs() < 2e-4);
        assert_eq!(mass("P"), (0.0, LinkerIonKind::Partner));
        assert!((mass("P-NH3").0 + 17.026549).abs() < 1e-4);
    }

    #[test]
    fn heterobifunctional_site_roles() {
        let cfg = edc();
        assert!(cfg.validate().is_ok());
        assert!(cfg.is_heterobifunctional());
        assert!((cfg.linker_mass() + 18.010565).abs() < 1e-5);

        // internal peptide: K is site1, D/E are site2; the C-terminal K is excluded
        let p = peptide("ADKEFK", "P", Position::Internal);
        assert_eq!(cfg.link_site_roles(&p), vec![(1, SITE2), (2, SITE1), (3, SITE2)]);
        // protein N-terminus (amine, site1) on residue 0, which is also an Asp (site2)
        let p = peptide("DAKFGR", "P", Position::Nterm);
        assert_eq!(cfg.link_site_roles(&p), vec![(0, SITE1 | SITE2), (2, SITE1)]);
        // protein C-terminal carboxyl (site2) on the last residue
        let p = peptide("AKFGR", "P", Position::Cterm);
        assert_eq!(cfg.link_site_roles(&p), vec![(1, SITE1), (4, SITE2)]);

        assert!(pairable(SITE1, SITE2) && pairable(SITE2, SITE1));
        assert!(!pairable(SITE1, SITE1) && !pairable(SITE2, SITE2));
        assert!(pairable(SITE1 | SITE2, SITE1));

        // explicit sites override the preset; both are needed
        let custom: CrosslinkSettings =
            serde_json::from_str(r#"{"mass": 50.0, "site1": "C", "site2": "K["}"#).unwrap();
        assert!(custom.validate().is_ok());
        assert_eq!(custom.hetero_sites(), Some(("C".into(), "K[".into())));
        let half: CrosslinkSettings = serde_json::from_str(r#"{"site1": "K"}"#).unwrap();
        assert!(half.validate().is_err());
        let bad: CrosslinkSettings =
            serde_json::from_str(r#"{"site1": "K", "site2": "d"}"#).unwrap();
        assert!(bad.validate().is_err());
        // homobifunctional reagents: every site takes either end
        let p = peptide("AKCDKEFK", "P", Position::Internal);
        assert_eq!(
            CrosslinkSettings::default().link_site_roles(&p),
            vec![(1, SITE1 | SITE2), (4, SITE1 | SITE2)]
        );
    }

    /// An isotope-labelled linker: a pair made with the heavy form is found
    /// by the heavy pass, and the merge keeps it first, marked heavy
    #[test]
    fn heavy_linker_form_is_searched() {
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = CrosslinkSettings { heavy_linker: Some(4.0 * DEUTERIUM_SHIFT), ..Default::default() };
        assert!(cfg.validate().is_ok());
        let heavy = cfg.heavy_form().unwrap();
        assert!((heavy.linker_mass() - cfg.linker_mass() - 4.025107).abs() < 1e-4);
        assert_eq!(cfg.linker_mass_for(1), heavy.linker_mass());
        assert_eq!(cfg.linker_mass_for(0), cfg.linker_mass());
        let query = linked_spectrum(&db, &a, &b, 3, 9, heavy.linker_mass());
        let light_hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        let heavy_hits = CrosslinkScorer::new(&sc, &heavy).score(&query);
        assert_eq!(heavy_hits.len(), 1, "{heavy_hits:?}");
        assert!(heavy_hits[0].precursor_ppm.abs() < 1.0);
        let merged = merge_linker_forms(light_hits, heavy_hits, 1);
        assert_eq!(merged.len(), 1);
        assert_eq!((merged[0].linker_label, merged[0].rank), (1, 1));
        assert_eq!(pair_set(&db, &merged[0]), vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 9)]);
        assert!(cfg.proforma_linker_for(1).starts_with('+') && cfg.proforma_linker_for(0) == cfg.proforma_linker());
        // cleavable linkers and disulfides are not labelled
        let dsso = CrosslinkSettings { reagent: Some(Reagent::Dsso), heavy_linker: Some(4.0), ..Default::default() };
        assert!(dsso.validate().is_err());
        let bad = CrosslinkSettings { heavy_linker: Some(-1.0), ..Default::default() };
        assert!(bad.validate().is_err());
    }

    /// Merging the two forms' matches: the other form's best match is an
    /// alternative when it is another crosslink, and through its own lead when
    /// it is the same one
    #[test]
    fn merging_linker_forms_counts_the_other_form() {
        let m = |score: f64, delta: f64, alpha: u32| CrosslinkMatch {
            kind: LinkKind::Inter,
            alpha: PeptideIx(alpha),
            beta: Some(PeptideIx(alpha + 1)),
            alpha_site: 2,
            beta_site: 1,
            hyperscore: score,
            delta_next: delta,
            rank: 1,
            ..Default::default()
        };
        let merged = merge_linker_forms(vec![m(30.0, 10.0, 1)], vec![m(25.0, 2.0, 7)], 1);
        assert_eq!((merged.len(), merged[0].linker_label), (1, 0));
        assert!((merged[0].delta_next - 5.0).abs() < 1e-9, "{}", merged[0].delta_next);
        let merged = merge_linker_forms(vec![m(30.0, 10.0, 1)], vec![m(25.0, 2.0, 1)], 1);
        assert!((merged[0].delta_next - 7.0).abs() < 1e-9, "{}", merged[0].delta_next);
        let merged = merge_linker_forms(vec![m(20.0, 10.0, 1)], vec![m(25.0, 2.0, 7)], 2);
        assert_eq!(merged.iter().map(|m| (m.linker_label, m.rank)).collect::<Vec<_>>(), vec![(1, 1), (0, 2)]);
    }

    #[test]
    fn finds_zero_length_link_between_lys_and_glu() {
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = edc();
        // GLE[K]VSTAAMQR (K, site1) to TDYHFPN[E]WKLIR (E, site2)
        let query = linked_spectrum(&db, &a, &b, 3, 7, cfg.linker_mass());
        for kernel in [None, Some(kernel_for(&db, &cfg))] {
            let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(kernel.as_ref().map(|k| k as &dyn ChainKernel));
            let hits = xl.score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            assert!(hits[0].precursor_ppm.abs() < 1.0);
            assert_eq!(
                pair_set(&db, &hits[0]),
                vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 7)]
            );
        }
    }

    #[test]
    fn heterobifunctional_never_links_like_groups() {
        // A Lys-Lys spectrum searched with EDC chemistry: whatever is reported
        // must still join an amine to a carboxyl
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = edc();
        let query = linked_spectrum(&db, &a, &b, 3, 9, cfg.linker_mass());
        for hit in CrosslinkScorer::new(&sc, &cfg).score(&query) {
            let roles = |ix: PeptideIx, site: u16| {
                cfg.link_site_roles(&db[ix])
                    .into_iter()
                    .find(|&(s, _)| s == site as usize)
                    .map(|(_, r)| r)
                    .unwrap()
            };
            let ra = roles(hit.alpha, hit.alpha_site);
            let rb = roles(hit.beta.unwrap(), hit.beta_site);
            assert!(pairable(ra, rb), "{hit:?}");
        }
    }

    #[test]
    fn finds_heterobifunctional_cleavable_link() {
        // A hypothetical DSSO-like linker reacting with K at one end and D/E at the other
        let cfg: CrosslinkSettings = serde_json::from_str(
            r#"{"mass": 158.00376, "cleavable": {"short": 54.01056, "long": 103.9932},
                "site1": "K", "site2": "DE"}"#,
        )
        .unwrap();
        assert!(cfg.validate().is_ok());
        let stubs = cfg.stubs().unwrap();
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let xl = CrosslinkScorer::new(&sc, &cfg);

        let mut ions = stubbed_ions(&a, &db.modifications, 3, &stubs);
        ions.extend(stubbed_ions(&b, &db.modifications, 7, &stubs));
        for p in [&a, &b] {
            ions.push((Kind::B, p.monoisotopic + stubs.short));
            ions.push((Kind::B, p.monoisotopic + stubs.long));
        }
        let query = spectrum(a.monoisotopic + b.monoisotopic + cfg.linker_mass(), 4, &ions);
        let hits = xl.score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(
            pair_set(&db, &hits[0]),
            vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 7)]
        );
    }

    #[test]
    fn precursors_without_a_charge_try_their_mobility_charges() {
        let db = database(distractors(20));
        let sc = scorer(&db); // charges 2 to 4, isotope errors 0
        let cfg = CrosslinkSettings::default();
        let xl = CrosslinkScorer::new(&sc, &cfg);
        // a Bruker precursor without a charge, whose mobility allows 3+ and 4+
        let charge_less = Precursor { mz: 1000.0, allowed_charges: Some((1 << 3) | (1 << 4)), ..Default::default() };
        let got: Vec<(u8, i8, i8)> = xl.precursor_hypotheses(&charge_less).iter().map(|&(_, z, lo, hi)| (z, lo, hi)).collect();
        assert_eq!(got, vec![(3, 0, 0), (4, 0, 0)]);
        // `instrument`: every charge
        let off = CrosslinkSettings { precursors: PrecursorSource::Instrument, ..Default::default() };
        let got: Vec<(u8, i8, i8)> = CrosslinkScorer::new(&sc, &off).precursor_hypotheses(&charge_less).iter().map(|&(_, z, lo, hi)| (z, lo, hi)).collect();
        assert_eq!(got, vec![(2, 0, 0), (3, 0, 0), (4, 0, 0)]);
        // a recorded charge and a monoisotopic m/z: as before
        let mono = Precursor { mz: 1000.0, charge: Some(3), ..Default::default() };
        assert_eq!(xl.precursor_hypotheses(&mono).iter().map(|&(_, z, lo, hi)| (z, lo, hi)).collect::<Vec<_>>(), vec![(3, 0, 0)]);
        assert!(((xl.precursor_hypotheses(&mono)[0].0) - (1000.0 - PROTON) * 3.0).abs() < 1e-3);
    }

    #[test]
    fn precursor_settings_are_checked() {
        let parse = |json: &str| serde_json::from_str::<CrosslinkSettings>(json);
        assert_eq!(CrosslinkSettings::default().precursors, PrecursorSource::Ms1, "the MS1 finder is on by default");
        assert_eq!(parse("{}").unwrap().precursors, PrecursorSource::Ms1);
        assert_eq!(parse(r#"{"precursors": "instrument"}"#).unwrap().precursors, PrecursorSource::Instrument);
        assert!(parse(r#"{"precursors": "file", "precursor_lists": ["lists"]}"#).unwrap().validate().is_ok());
        assert!(parse(r#"{"precursors": "file"}"#).unwrap().validate().unwrap_err().contains("precursor_lists"));
        assert!(parse(r#"{"precursor_lists": ["lists"]}"#).unwrap().validate().is_err(), "lists without `file`");
        assert!(parse(r#"{"precursors": "pparse"}"#).is_err());
        for p in PrecursorSource::ALL {
            assert_eq!(serde_json::to_value(p).unwrap(), serde_json::json!(p.key()));
        }
    }

    #[test]
    fn amine_favor_takes_the_nhs_ester_ends() {
        let ksty = CrosslinkSettings { residues: "KSTY".into(), ..Default::default() };
        let favor = AmineFavor::of(&ksty);
        assert!(favor.any());
        // a K, and the free protein N-terminus at residue 0 (an S here)
        let nterm = peptide("SAKTR", "P", Position::Nterm);
        assert!(favor.at(&nterm, 2, SITE1 | SITE2));
        assert!(favor.at(&nterm, 0, SITE1 | SITE2));
        assert!(!favor.at(&nterm, 3, SITE1 | SITE2));
        // inside the protein, residue 0 is only an S; so it is without protein N-termini
        let inner = peptide("SAKTR", "P", Position::Internal);
        assert!(!favor.at(&inner, 0, SITE1 | SITE2));
        let no_nterm = CrosslinkSettings { protein_nterm: false, ..ksty.clone() };
        assert!(!AmineFavor::of(&no_nterm).at(&nterm, 0, SITE1 | SITE2));
        assert_eq!(favor.ends(&nterm, 2, SITE1 | SITE2, &inner, 3, SITE1 | SITE2), 1);
        assert_eq!(favor.ends(&nterm, 0, SITE1 | SITE2, &inner, 2, SITE1 | SITE2), 2);
        // nothing to choose between (K only; EDC's amine end), or off
        for cfg in [
            CrosslinkSettings::default(),
            CrosslinkSettings { reagent: Some(Reagent::Edc), ..Default::default() },
            CrosslinkSettings { favor_lysine: false, ..ksty.clone() },
        ] {
            assert!(!AmineFavor::of(&cfg).any(), "{cfg:?}");
        }
        // SDA: the NHS ester end (site 1), not the carbene (site 2)
        let sda = AmineFavor::of(&CrosslinkSettings { reagent: Some(Reagent::Sda), ..Default::default() });
        assert!(sda.at(&inner, 2, SITE1) && !sda.at(&inner, 2, SITE2));
        // a K that may take either end, linked to an L (carbene only), takes the NHS ester
        let other = peptide("LAGR", "P2", Position::Internal);
        assert_eq!(sda.ends(&inner, 2, SITE1 | SITE2, &other, 0, SITE2), 1);
        assert_eq!(sda.ends(&inner, 3, SITE1 | SITE2, &other, 0, SITE2), 0);
    }

    /// `ions` without those that differ between `other` (value by value)
    fn common_ions(ions: Vec<(Kind, f32)>, other: &[(Kind, f32)]) -> Vec<(Kind, f32)> {
        ions.into_iter().filter(|x| other.contains(x)).collect()
    }

    #[test]
    fn a_tie_between_link_sites_goes_to_the_lysine() {
        // S3 and K4 side by side: only the ions between them tell them apart,
        // and the spectrum has none of those
        let a = peptide("GLESKVTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let kinds = [Kind::B, Kind::Y];
        let at = |site: usize| chain_ions(&a, &db.modifications, &kinds, Link::Single { site, shift: b.monoisotopic + DSS });
        let mut ions = common_ions(at(4), &at(3));
        assert!(ions.len() < at(4).len());
        ions.extend(chain_ions(&b, &db.modifications, &kinds, Link::Single { site: 9, shift: a.monoisotopic + DSS }));
        let query = spectrum(a.monoisotopic + b.monoisotopic + DSS, 3, &ions);
        let ksty = CrosslinkSettings { residues: "KSTY".into(), ..Default::default() };
        let site_of_a = |cfg: &CrosslinkSettings| {
            let hits = CrosslinkScorer::new(&sc, cfg).score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            let sites = pair_set(&db, &hits[0]);
            assert!(sites.contains(&("TDYHFPNEWKLIR".to_string(), 9)), "{sites:?}");
            (sites.iter().find(|(s, _)| s == "GLESKVTAAMQR").unwrap().1, hits[0].hyperscore)
        };
        let (with, score_with) = site_of_a(&ksty);
        let (without, score_without) = site_of_a(&CrosslinkSettings { favor_lysine: false, ..ksty.clone() });
        assert_eq!((with, without), (4, 3), "the K with favor_lysine, else the first of the tied sites");
        assert_eq!(score_with, score_without, "only the tie changes");
    }

    #[test]
    fn a_tie_between_loop_link_sites_goes_to_the_lysine() {
        // K2 to K9 or to the S8 next to it, with no ion between S8 and K9
        let a = peptide("AEKLMNPQSKVGR", "PROT_A", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let kinds = [Kind::B, Kind::Y];
        let at = |second: usize| chain_ions(&a, &db.modifications, &kinds, Link::Loop { first: 2, second, shift: DSS });
        let query = spectrum(a.monoisotopic + DSS, 3, &common_ions(at(9), &at(8)));
        let ksty = CrosslinkSettings { residues: "KSTY".into(), ..Default::default() };
        let sites = |cfg: &CrosslinkSettings| {
            let hits = CrosslinkScorer::new(&sc, cfg).score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            assert_eq!(hits[0].kind, LinkKind::Loop);
            (hits[0].alpha_site, hits[0].beta_site)
        };
        assert_eq!(sites(&ksty), (2, 9));
        assert_eq!(sites(&CrosslinkSettings { favor_lysine: false, ..ksty.clone() }), (2, 8));
    }

    #[test]
    fn a_tie_between_cleavable_link_sites_goes_to_the_lysine() {
        let base: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "dsso", "residues": "KSTY"}"#).unwrap();
        let stubs = base.stubs().unwrap();
        let a = peptide("GLESKVTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let mut ions = common_ions(stubbed_ions(&a, &db.modifications, 4, &stubs), &stubbed_ions(&a, &db.modifications, 3, &stubs));
        ions.extend(stubbed_ions(&b, &db.modifications, 9, &stubs));
        for p in [&a, &b] {
            ions.push((Kind::B, p.monoisotopic + stubs.short));
            ions.push((Kind::B, p.monoisotopic + stubs.long));
        }
        let query = spectrum(a.monoisotopic + b.monoisotopic + base.linker_mass(), 4, &ions);
        let site_of_a = |cfg: &CrosslinkSettings| {
            let hits = CrosslinkScorer::new(&sc, cfg).score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            pair_set(&db, &hits[0]).into_iter().find(|(s, _)| s == "GLESKVTAAMQR").unwrap().1
        };
        assert_eq!(site_of_a(&base), 4);
        assert_eq!(site_of_a(&CrosslinkSettings { favor_lysine: false, ..base.clone() }), 3);
    }

    #[test]
    fn finds_inter_peptide_link() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let (site_a, site_b) = (3usize, 9usize);

        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let xl = CrosslinkScorer::new(&sc, &cfg);

        let kinds = [Kind::B, Kind::Y];
        let mut ions = chain_ions(
            &a,
            &db.modifications,
            &kinds,
            Link::Single {
                site: site_a,
                shift: b.monoisotopic + DSS,
            },
        );
        ions.extend(chain_ions(
            &b,
            &db.modifications,
            &kinds,
            Link::Single {
                site: site_b,
                shift: a.monoisotopic + DSS,
            },
        ));
        let precursor = a.monoisotopic + b.monoisotopic + DSS;
        let query = spectrum(precursor, 3, &ions);

        let hits = xl.score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let hit = &hits[0];
        assert_eq!(hit.kind, LinkKind::Inter);
        assert_eq!(hit.class, PairClass::TT);
        assert!(!hit.intra_protein);
        assert!(hit.precursor_ppm.abs() < 1.0, "ppm {}", hit.precursor_ppm);
        assert!((hit.calcmass - precursor).abs() < 1e-3);

        // Alpha/beta ordering is by chain score, so check the pair as a set
        let seq = |ix: PeptideIx| String::from_utf8(db[ix].sequence.to_vec()).unwrap();
        let mut found = vec![
            (seq(hit.alpha), hit.alpha_site as usize),
            (seq(hit.beta.unwrap()), hit.beta_site as usize),
        ];
        found.sort();
        let mut expected = vec![("GLEKVSTAAMQR".to_string(), site_a), ("TDYHFPNEWKLIR".to_string(), site_b)];
        expected.sort();
        assert_eq!(found, expected);
        assert!(hit.alpha_matched >= 3 && hit.beta_matched >= 3);
        // the partner evidence is reported; stub peaks only for MS-cleavable linkers
        assert!(hit.partners >= 1, "{hit:?}");
        assert_eq!(hit.partner_margin.is_nan(), hit.partners == 1);
        assert!(hit.stub_intensity.is_nan());
    }

    #[test]
    fn finds_loop_link() {
        // Loop-links are found through the unshifted ions *outside* the ring, so
        // the linked residues need flanking sequence (here K10 .. K19, 1-based)
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let xl = CrosslinkScorer::new(&sc, &cfg);

        let ions = chain_ions(
            &l,
            &db.modifications,
            &[Kind::B, Kind::Y],
            Link::Loop {
                first: 9,
                second: 18,
                shift: DSS,
            },
        );
        let query = spectrum(l.monoisotopic + DSS, 3, &ions);
        let hits = xl.score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].kind, LinkKind::Loop);
        assert_eq!((hits[0].alpha_site, hits[0].beta_site), (9, 18));
        assert!(hits[0].intra_protein);
        assert!(hits[0].precursor_ppm.abs() < 1.0);
        assert!(hits[0].alpha_linked >= cfg.min_linked_peaks, "{:?}", hits[0]);
    }

    #[test]
    fn loop_link_needs_linker_carrying_ions() {
        // The right peptide with some other modification of about the linker's
        // mass: its spectrum has the ions outside the ring but none that carry
        // the linker, so only the precursor mass says "loop-link"
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let link = Link::Loop { first: 9, second: 18, shift: DSS };
        let all = chain_ions(&l, &db.modifications, &[Kind::B, Kind::Y], link);
        let linked = linked_ions(&l, &db.modifications, &[Kind::B, Kind::Y], link);
        // ions that span the whole ring: b19 and longer, and the y ions that
        // still contain K10
        assert_eq!(linked.len(), (l.sequence.len() - 1 - 18) + 9);
        let unlinked = all.iter().filter(|ion| !linked.contains(ion)).copied().collect::<Vec<_>>();
        let query = spectrum(l.monoisotopic + DSS, 3, &unlinked);

        let cfg = CrosslinkSettings::default();
        assert!(CrosslinkScorer::new(&sc, &cfg).score(&query).is_empty());
        // the check can be switched off
        let off = CrosslinkSettings { min_linked_peaks: 0, ..Default::default() };
        let hits = CrosslinkScorer::new(&sc, &off).score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].alpha_linked, 0);
    }

    #[test]
    fn linear_peptide_spectrum_yields_no_crosslink() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let xl = CrosslinkScorer::new(&sc, &cfg);

        // An ordinary linear spectrum: precursor is just the peptide
        let ions = IonSeries::new(&a, Kind::B, &db.modifications)
            .chain(IonSeries::new(&a, Kind::Y, &db.modifications))
            .map(|i| (i.kind, i.monoisotopic_mass))
            .collect::<Vec<_>>();
        let query = spectrum(a.monoisotopic, 2, &ions);
        assert!(xl.score(&query).is_empty());
    }

    #[test]
    fn linker_formulas_weigh_the_linker_mass() {
        use Reagent::*;
        for r in [Dss, Bs3, Dsg, Bs2g, Dsso, Dsbu, Dsau, Dspu, Edc, Dmtmm, Clixlink, Phox, Tbdspp, Sda, Tg2, Disulfide] {
            let cfg = CrosslinkSettings { reagent: Some(r), ..Default::default() };
            let f = crate::formula::Formula::parse(cfg.linker_formula().unwrap()).unwrap();
            assert!((f.mass() - cfg.linker_mass() as f64).abs() < 2e-4, "{r:?}: {} vs {}", f.mass(), cfg.linker_mass());
        }
        let custom = CrosslinkSettings { mass: Some(123.4), ..Default::default() };
        assert_eq!(custom.linker_formula(), None);
    }

    #[test]
    fn precursor_mass_matches_formula() {
        // M = m(A) + m(B) + linker, where each m already includes one water
        let a = peptide("GLEKVSTAAMQR", "A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "B", Position::Internal);
        let residues = |p: &Peptide| p.sequence.iter().map(|&c| crate::mass::monoisotopic(c)).sum::<f32>();
        let expected = residues(&a) + residues(&b) + 2.0 * H2O + DSS;
        assert!((a.monoisotopic + b.monoisotopic + DSS - expected).abs() < 1e-3);
    }

    fn dsso() -> CrosslinkSettings {
        CrosslinkSettings {
            reagent: Some(Reagent::Dsso),
            ..Default::default()
        }
    }

    /// Ions of one DSSO-cleaved chain: linear ions outside the linked residue,
    /// and stub-bearing ions (alternating short/long stub) containing it
    fn stubbed_ions(p: &Peptide, mods: &Modifications, site: usize, stubs: &CleavableStubs) -> Vec<(Kind, f32)> {
        let kinds = [Kind::B, Kind::Y];
        let plain = chain_ions(p, mods, &kinds, Link::Single { site, shift: 0.0 });
        let short = chain_ions(p, mods, &kinds, Link::Single { site, shift: stubs.short });
        let long = chain_ions(p, mods, &kinds, Link::Single { site, shift: stubs.long });
        plain
            .iter()
            .enumerate()
            .map(|(i, &(kind, m))| {
                if short[i].1 == m {
                    (kind, m)
                } else if i % 2 == 0 {
                    short[i]
                } else {
                    long[i]
                }
            })
            .collect()
    }

    #[test]
    fn reagent_presets_and_validation() {
        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "dsso"}"#).unwrap();
        assert!(cfg.validate().is_ok());
        assert!(cfg.is_cleavable());
        assert!((cfg.linker_mass() - 158.00376).abs() < 1e-4);
        let stubs = cfg.stubs().unwrap();
        assert!((stubs.long - stubs.short - 49.98264).abs() < 1e-3);

        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "dsbu"}"#).unwrap();
        assert!(cfg.validate().is_ok());
        let stubs = cfg.stubs().unwrap();
        assert!((stubs.long - stubs.short - 25.97927).abs() < 1e-3);
        assert!((stubs.short + stubs.long - cfg.linker_mass()).abs() < 1e-3);

        // non-cleavable presets and the default
        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "bs3"}"#).unwrap();
        assert!(!cfg.is_cleavable());
        assert!(!CrosslinkSettings::default().is_cleavable());

        // a preset can't be mixed with custom chemistry
        let both: CrosslinkSettings =
            serde_json::from_str(r#"{"reagent": "dsso", "mass": 100.0}"#).unwrap();
        assert!(both.validate().is_err());

        // a cleavable preset's stubs can be overridden, a non-cleavable one has none
        let dsso: CrosslinkSettings = serde_json::from_str(
            r#"{"reagent": "dsso", "cleavable": {"short": 54.01056, "long": 103.9932, "alt": []}}"#,
        )
        .unwrap();
        assert!(dsso.validate().is_ok());
        assert!(dsso.stubs().unwrap().alt.is_empty());
        let bs3: CrosslinkSettings = serde_json::from_str(
            r#"{"reagent": "bs3", "cleavable": {"short": 54.01056, "long": 84.0575}}"#,
        )
        .unwrap();
        assert!(bs3.validate().is_err());

        // custom cleavable: stubs must add up to the linker mass
        let bad: CrosslinkSettings = serde_json::from_str(
            r#"{"mass": 158.0, "cleavable": {"short": 54.0, "long": 90.0}}"#,
        )
        .unwrap();
        assert!(bad.validate().unwrap_err().contains("must equal"));
        let good: CrosslinkSettings = serde_json::from_str(
            r#"{"mass": 158.00376, "cleavable": {"short": 54.01056, "long": 103.9932}}"#,
        )
        .unwrap();
        assert!(good.validate().is_ok());
    }

    #[test]
    fn urea_phosphonate_and_diazirine_presets() {
        // DSAU and DSPU: DSBU's urea with C2 and C3 arms, so its stubs (an
        // amine and an isocyanate, 25.979 Da apart) shorter by CH2 and C2H4
        for (key, mass, short) in [("dsau", 140.02219, 57.02146), ("dspu", 168.05349, 71.03711)] {
            let cfg: CrosslinkSettings = serde_json::from_str(&format!(r#"{{"reagent": "{key}"}}"#)).unwrap();
            assert!(cfg.validate().is_ok(), "{key}");
            assert!((cfg.linker_mass() - mass).abs() < 1e-4, "{key}");
            let stubs = cfg.stubs().unwrap();
            assert!((stubs.short - short).abs() < 1e-4, "{key}");
            assert!((stubs.long - stubs.short - 25.97927).abs() < 1e-3, "{key}");
            assert!((stubs.short + stubs.long - cfg.linker_mass()).abs() < 1e-3, "{key}");
        }
        let dsbu = Reagent::Dsbu.stubs().unwrap();
        assert!((dsbu.short - Reagent::Dspu.stubs().unwrap().short - 14.01565).abs() < 1e-3);
        assert!((dsbu.short - Reagent::Dsau.stubs().unwrap().short - 28.0313).abs() < 1e-3);
        // PhoX, and TBDSPP once TFA has removed its tert-butyl groups: C8H3O5P
        for key in ["phox", "tbdspp"] {
            let cfg: CrosslinkSettings = serde_json::from_str(&format!(r#"{{"reagent": "{key}"}}"#)).unwrap();
            assert!(cfg.validate().is_ok() && !cfg.is_cleavable() && !cfg.is_heterobifunctional(), "{key}");
            assert!((cfg.linker_mass() - 209.97181).abs() < 1e-4, "{key}");
        }
        // SDA: C5H6O, from an amine (or S, T, Y) to any residue
        let sda: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "sda"}"#).unwrap();
        assert!(sda.validate().is_ok() && !sda.is_cleavable() && sda.is_heterobifunctional());
        assert!((sda.linker_mass() - 82.04186).abs() < 1e-4);
        // every residue but the C-terminal K takes the carbene; K the NHS ester too
        let p = peptide("AKGDKEFK", "P", Position::Internal);
        assert_eq!(
            sda.link_site_roles(&p),
            vec![(0, SITE2), (1, SITE1 | SITE2), (2, SITE2), (3, SITE2), (4, SITE1 | SITE2), (5, SITE2), (6, SITE2)]
        );
        let names = [Reagent::Phox, Reagent::Tbdspp, Reagent::Sda, Reagent::Dsau, Reagent::Dspu].map(Reagent::name);
        assert_eq!(names, ["PhoX", "TBDSPP", "SDA", "DSAU", "DSPU"]);
    }

    #[test]
    fn finds_a_photo_link_from_lys_to_any_residue() {
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = CrosslinkSettings { reagent: Some(Reagent::Sda), ..Default::default() };
        // GLE[K]VSTAAMQR (K, the NHS ester) to TDYH[F]PNEWKLIR (F, the carbene)
        let query = linked_spectrum(&db, &a, &b, 3, 4, cfg.linker_mass());
        for kernel in [None, Some(kernel_for(&db, &cfg))] {
            let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(kernel.as_ref().map(|k| k as &dyn ChainKernel));
            let hits = xl.score(&query);
            assert!(!hits.is_empty());
            assert!(hits[0].precursor_ppm.abs() < 1.0);
            assert_eq!(
                pair_set(&db, &hits[0]),
                vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 4)]
            );
        }
    }

    /// Searching only the linear search's proteins needs the linear search
    #[test]
    fn linear_proteins_need_the_linear_search() {
        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "dsso"}"#).unwrap();
        assert!(!cfg.linear_proteins && (cfg.linear_protein_fdr - 0.01).abs() < 1e-9);
        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "dsso", "linear_proteins": true}"#).unwrap();
        assert!(cfg.validate().is_ok() && cfg.linear_search);
        let off: CrosslinkSettings =
            serde_json::from_str(r#"{"reagent": "dsso", "linear_proteins": true, "linear_search": false}"#).unwrap();
        assert!(off.validate().unwrap_err().contains("linear_search"));
        let bad: CrosslinkSettings =
            serde_json::from_str(r#"{"linear_proteins": true, "linear_protein_fdr": 0.0}"#).unwrap();
        assert!(bad.validate().unwrap_err().contains("linear_protein_fdr"));

        // skipping the spectra the linear search explains: with or without
        // the proteins, never without the linear search
        let skip: CrosslinkSettings = serde_json::from_str(r#"{"skip_linear_spectra": true}"#).unwrap();
        assert!(skip.validate().is_ok() && skip.linear_first() && !skip.linear_proteins);
        assert!((skip.linear_spectrum_fdr - 0.01).abs() < 1e-9);
        assert!(!CrosslinkSettings::default().linear_first());
        let off: CrosslinkSettings =
            serde_json::from_str(r#"{"skip_linear_spectra": true, "linear_search": false}"#).unwrap();
        assert!(off.validate().unwrap_err().contains("skip_linear_spectra"));
        let bad: CrosslinkSettings =
            serde_json::from_str(r#"{"skip_linear_spectra": true, "linear_spectrum_fdr": 1.5}"#).unwrap();
        assert!(bad.validate().unwrap_err().contains("linear_spectrum_fdr"));
    }

    /// A confident target crosslink match of `a` and `b`, as `assign_q_values` leaves it
    fn confident_csm(db: &IndexedDatabase, a: &str, b: &str, file_id: usize, rt: f32) -> CrosslinkMatch {
        let ix = |seq: &str| {
            PeptideIx(db.peptides.iter().position(|p| p.sequence.as_ref() == seq.as_bytes()).unwrap() as u32)
        };
        let (a, b) = (ix(a), ix(b));
        CrosslinkMatch {
            kind: LinkKind::Inter,
            class: PairClass::TT,
            alpha: a,
            beta: Some(b),
            alpha_site: 3,
            beta_site: 9,
            file_id,
            rt,
            calcmass: db[a].monoisotopic + db[b].monoisotopic + DSS,
            hyperscore: 30.0,
            rank: 1,
            ..Default::default()
        }
    }

    /// MS1 scans around `apex` with a Gaussian elution profile of the species'
    /// isotope envelope at charge `z`, scaled by `height`
    fn ms1_run(file_id: usize, mass: f32, z: u8, envelope: [f32; 3], apex: f32, height: f32) -> Vec<ProcessedSpectrum> {
        (0..=50)
            .map(|i| {
                let rt = apex - 0.5 + i as f32 * 0.02;
                let profile = height * (-0.5 * ((rt - apex) / 0.1).powi(2)).exp();
                // the species plus an unrelated peak
                let mut peaks = (0..3)
                    .map(|iso| ((mass + iso as f32 * NEUTRON) / z as f32, envelope[iso] * profile))
                    .collect::<Vec<_>>();
                peaks.push((523.27, 1000.0));
                peaks.sort_by(|x, y| x.0.total_cmp(&y.0));
                ProcessedSpectrum {
                    level: 1,
                    id: format!("ms1_{i}"),
                    file_id,
                    scan_start_time: rt,
                    masses: peaks.iter().map(|p| p.0).collect(),
                    intensities: peaks.iter().map(|p| p.1).collect(),
                    ..Default::default()
                }
            })
            .chain(std::iter::once(ProcessedSpectrum {
                level: 1,
                file_id,
                scan_start_time: 100.0,
                ..Default::default()
            }))
            .collect()
    }

    #[test]
    fn crosslink_lfq_measures_relative_abundance() {
        use crate::crosslink_quant::quantify_lfq;
        use crate::lfq::LfqSettings;

        let (db, _, _) = pair_fixture();
        let cfg = CrosslinkSettings::default();
        let csm = confident_csm(&db, "GLEKVSTAAMQR", "TDYHFPNEWKLIR", 0, 50.0);
        let (pa, pb) = (&db[csm.alpha], &db[csm.beta.unwrap()]);
        let composition = pa
            .sequence
            .iter()
            .chain(pb.sequence.iter())
            .map(|r| crate::mass::composition(*r))
            .sum::<crate::mass::Composition>();
        let (lc, ls) = cfg.linker_composition();
        let envelope = crate::isotopes::peptide_isotopes(composition.carbon + lc, composition.sulfur + ls);

        // Run 1 holds three times as much of the crosslink as run 0
        let mut ms1 = ms1_run(0, csm.calcmass, 3, envelope, 50.0, 1e6);
        ms1.extend(ms1_run(1, csm.calcmass, 3, envelope, 50.0, 3e6));

        let found = quantify_lfq(&[csm], &cfg, &LfqSettings::default(), &db, &ms1, 2, (3, 3));
        let targets = found.iter().filter(|q| !q.decoy).collect::<Vec<_>>();
        assert_eq!(targets.len(), 1, "{found:?}");
        let areas = &targets[0].areas;
        assert!(areas[0] > 0.0);
        let ratio = areas[1] / areas[0];
        assert!((ratio - 3.0).abs() < 0.3, "ratio {ratio}, areas {areas:?}");
        assert!(targets[0].peak.spectral_angle > 0.9);
        assert_eq!(targets[0].csm, 0);

        // nothing passes the q-value cutoff: nothing to quantify
        let mut doubtful = confident_csm(&db, "GLEKVSTAAMQR", "TDYHFPNEWKLIR", 0, 50.0);
        doubtful.crosslink_q = 0.5;
        assert!(quantify_lfq(&[doubtful], &cfg, &LfqSettings::default(), &db, &ms1, 2, (3, 3)).is_empty());
    }

    #[test]
    fn crosslink_runs_are_aligned_on_shared_species() {
        use crate::crosslink_quant::align_runs;
        let (db, _, _) = pair_fixture();
        // run 1 elutes everything 10% later
        let mut matches = Vec::new();
        for (k, rt) in [20.0f32, 40.0, 60.0, 80.0].into_iter().enumerate() {
            let mut a = confident_csm(&db, "GLEKVSTAAMQR", "TDYHFPNEWKLIR", 0, rt);
            let mut b = confident_csm(&db, "GLEKVSTAAMQR", "TDYHFPNEWKLIR", 1, rt * 1.1);
            // distinct species per retention time
            a.alpha = PeptideIx(k as u32);
            b.alpha = PeptideIx(k as u32);
            matches.push(a);
            matches.push(b);
        }
        let species = (0..4).map(|k| vec![2 * k, 2 * k + 1]).collect::<Vec<_>>();
        let ms1 = vec![
            ProcessedSpectrum { file_id: 0, scan_start_time: 100.0, ..Default::default() },
            ProcessedSpectrum { file_id: 1, scan_start_time: 100.0, ..Default::default() },
        ];
        use crate::ml::retention_alignment::AlignmentMethod;
        for method in [AlignmentMethod::Linear, AlignmentMethod::Nonlinear] {
            let al = align_runs(&matches, &species, &ms1, 2, method);
            for rt in [20.0f32, 40.0, 60.0, 80.0] {
                assert!((al[0].transform(rt) - al[1].transform(rt * 1.1)).abs() < 1e-3, "{method:?}");
            }
            // a single shared species is too little to fit: identity
            let al = align_runs(&matches[..2], &[vec![0, 1]], &ms1, 2, method);
            assert_eq!((al[1].slope, al[1].intercept), (1.0, 0.0));
        }
    }

    #[test]
    fn neutral_candidates_handle_unknown_charge() {
        let mut q = ProcessedSpectrum {
            masses: vec![500.0, 1000.0],
            intensities: vec![1.0, 1.0],
            charges: vec![1, 3],
            ..Default::default()
        };
        // charge-1 peak: hypotheses z=1,2; deisotoped 3+ peak already neutral
        assert_eq!(neutral_candidates(&q, 2), vec![500.0, 1000.0, 1000.0]);
        q.charges = vec![1, 1];
        assert_eq!(neutral_candidates(&q, 2), vec![500.0, 1000.0, 1000.0, 2000.0]);
    }

    #[test]
    fn finds_cleavable_crosslink() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let (site_a, site_b) = (3usize, 9usize);
        let cfg = dsso();
        let stubs = cfg.stubs().unwrap();

        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let xl = CrosslinkScorer::new(&sc, &cfg);

        let mut ions = stubbed_ions(&a, &db.modifications, site_a, &stubs);
        ions.extend(stubbed_ions(&b, &db.modifications, site_b, &stubs));
        // the four doublet peaks: each peptide with its short and long stub
        for p in [&a, &b] {
            ions.push((Kind::B, p.monoisotopic + stubs.short));
            ions.push((Kind::B, p.monoisotopic + stubs.long));
        }
        let precursor = a.monoisotopic + b.monoisotopic + cfg.linker_mass();
        let query = spectrum(precursor, 4, &ions);

        let hits = xl.score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let hit = &hits[0];
        assert_eq!(hit.class, PairClass::TT);
        assert_eq!(hit.stub_peaks, 4);
        assert!(hit.precursor_ppm.abs() < 1.0, "ppm {}", hit.precursor_ppm);
        // the four doublet peaks (each at 1+ and 2+) hold a share of the intensity
        let doublets: f32 = [&a, &b]
            .iter()
            .flat_map(|p| [p.monoisotopic + stubs.short, p.monoisotopic + stubs.long])
            .flat_map(|m| [m, m / 2.0])
            .map(|m| query.masses.iter().zip(&query.intensities).filter(|(&x, _)| (x - m).abs() < 1e-3).map(|(_, &i)| i).sum::<f32>())
            .sum();
        let total: f32 = query.intensities.iter().sum();
        assert!(hit.stub_intensity >= doublets / total - 1e-6 && hit.stub_intensity < 1.0, "{} {}", hit.stub_intensity, doublets / total);
        assert!(hit.partners >= 1);

        let seq = |ix: PeptideIx| String::from_utf8(db[ix].sequence.to_vec()).unwrap();
        let mut found = vec![
            (seq(hit.alpha), hit.alpha_site as usize),
            (seq(hit.beta.unwrap()), hit.beta_site as usize),
        ];
        found.sort();
        let mut expected = vec![
            ("GLEKVSTAAMQR".to_string(), site_a),
            ("TDYHFPNEWKLIR".to_string(), site_b),
        ];
        expected.sort();
        assert_eq!(found, expected);
    }

    /// With `annotate_matches`, a pair's matched ions are kept for spectral
    /// libraries: both chains, both charges, the linked ones with the partner
    /// peptide and linker (non-cleavable) or a stub (MS-cleavable)
    #[test]
    fn annotates_matched_fragments() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let (site_a, site_b) = (3usize, 9usize);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let mut sc = scorer(&db);

        // non-cleavable: only searched when asked for
        let cfg = CrosslinkSettings::default();
        let query = linked_spectrum(&db, &a, &b, site_a, site_b, DSS);
        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        assert!(hits[0].fragments.is_none());
        sc.annotate_matches = true;
        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        let hit = &hits[0];
        let fragments = hit.fragments.as_ref().expect("annotated");
        let alpha_is_a = db[hit.alpha].sequence == a.sequence;
        let (alpha, beta) = if alpha_is_a { (&a, &b) } else { (&b, &a) };
        let alpha_site = if alpha_is_a { site_a } else { site_b };
        let n = (alpha.sequence.len() - 1 + beta.sequence.len() - 1) * 2 * 2;
        assert!(fragments.len() >= n * 9 / 10, "{} of {n}", fragments.len());
        for f in fragments.iter() {
            let (p, partner) = if f.peptide == 0 { (alpha, beta) } else { (beta, alpha) };
            assert_eq!(f.linked, f.shift != 0.0);
            if f.linked {
                assert!((f.shift - (partner.monoisotopic + DSS)).abs() < 1e-3);
            }
            let n_terminal = matches!(f.kind, Kind::B);
            let site = if f.peptide == 0 { alpha_site } else if alpha_is_a { site_b } else { site_a };
            let contains = if n_terminal { f.number as usize > site } else { p.sequence.len() - (f.number as usize) <= site };
            assert_eq!(f.linked, contains, "{f:?}");
            assert!(f.charge == 1 || f.charge == 2);
        }
        assert!(fragments.iter().any(|f| f.peptide == 1 && f.linked));
        // the m/z of an ion: (mass + shift) / z + proton
        let y3 = fragments.iter().find(|f| f.peptide == 0 && f.kind == Kind::Y && f.number == 3 && f.charge == 2).unwrap();
        let mass = IonSeries::new(alpha, Kind::Y, &db.modifications).nth(alpha.sequence.len() - 4).unwrap().monoisotopic_mass;
        assert!((y3.mz - ((mass + y3.shift) / 2.0 + PROTON)).abs() < 1e-3);

        // MS-cleavable: linked ions carry one of the stubs
        let cfg = dsso();
        let stubs = cfg.stubs().unwrap();
        let mut ions = stubbed_ions(&a, &db.modifications, site_a, &stubs);
        ions.extend(stubbed_ions(&b, &db.modifications, site_b, &stubs));
        for p in [&a, &b] {
            ions.push((Kind::B, p.monoisotopic + stubs.short));
            ions.push((Kind::B, p.monoisotopic + stubs.long));
        }
        let query = spectrum(a.monoisotopic + b.monoisotopic + cfg.linker_mass(), 4, &ions);
        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        let fragments = hits[0].fragments.as_ref().expect("annotated");
        let linked: Vec<_> = fragments.iter().filter(|f| f.linked).collect();
        assert!(!linked.is_empty());
        assert!(linked.iter().all(|f| (f.shift - stubs.short).abs() < 1e-3 || (f.shift - stubs.long).abs() < 1e-3), "{linked:?}");
    }

    /// Stub-bearing ions of a chain on one arm of an asymmetric linker
    fn arm_ions(p: &Peptide, mods: &Modifications, site: usize, arm: &ArmStubs) -> Vec<(Kind, f32)> {
        let stubs = CleavableStubs { short: arm.short, long: arm.long, alt: arm.alt.clone(), other: None };
        stubbed_ions(p, mods, site, &stubs)
    }

    #[test]
    fn clixlink_stubs_and_validation() {
        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "clixlink"}"#).unwrap();
        assert!(cfg.validate().is_ok());
        assert!((cfg.linker_mass() - 267.05653).abs() < 1e-3);
        let stubs = cfg.stubs().unwrap();
        let arms = stubs.arms();
        assert_eq!(arms.len(), 2);
        // a cleavage leaves one arm's alkene and the other arm's sulfenic acid
        assert!((arms[0].short + arms[1].long - cfg.linker_mass()).abs() < 1e-3);
        assert!((arms[1].short + arms[0].long - cfg.linker_mass()).abs() < 1e-3);
        // both arms: alkene / sulfenic acid doublets 49.98 apart, thiol = sulfenic - H2O
        for arm in &arms {
            assert!((arm.delta() - 49.98264).abs() < 1e-3);
            assert!((arm.long - arm.alt[0] - 18.010565).abs() < 1e-3);
        }

        // custom asymmetric linker: the cross sums must match the linker mass
        let bad: CrosslinkSettings = serde_json::from_str(
            r#"{"mass": 267.05653, "cleavable": {"short": 54.01056, "long": 103.9932,
                "other": {"short": 160.0, "long": 213.04596}}}"#,
        )
        .unwrap();
        assert!(bad.validate().unwrap_err().contains("other arm's long stub"));
        let good: CrosslinkSettings = serde_json::from_str(
            r#"{"mass": 267.05653, "cleavable": {"short": 54.01056, "long": 103.9932, "alt": [85.98264],
                "other": {"short": 163.06333, "long": 213.04596, "alt": [195.0354]}}}"#,
        )
        .unwrap();
        assert!(good.validate().is_ok());
        assert_eq!(good.stubs(), cfg.stubs());
    }

    /// cliXlink leaves different stubs on its two arms; either arm may sit on
    /// either peptide, and both ways round must be found
    #[test]
    fn finds_asymmetric_cleavable_crosslink_both_ways() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let (site_a, site_b) = (3usize, 9usize);
        let cfg = CrosslinkSettings { reagent: Some(Reagent::Clixlink), ..Default::default() };
        let arms = cfg.stubs().unwrap().arms();

        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let xl = CrosslinkScorer::new(&sc, &cfg);
        let precursor = a.monoisotopic + b.monoisotopic + cfg.linker_mass();

        for (arm_a, arm_b) in [(0usize, 1usize), (1, 0)] {
            let (x, y) = (&arms[arm_a], &arms[arm_b]);
            let mut ions = arm_ions(&a, &db.modifications, site_a, x);
            ions.extend(arm_ions(&b, &db.modifications, site_b, y));
            // each peptide's doublet at its own arm's stubs
            ions.push((Kind::B, a.monoisotopic + x.short));
            ions.push((Kind::B, a.monoisotopic + x.long));
            ions.push((Kind::B, b.monoisotopic + y.short));
            ions.push((Kind::B, b.monoisotopic + y.long));
            let hits = xl.score(&spectrum(precursor, 4, &ions));
            assert_eq!(hits.len(), 1, "arms {arm_a}/{arm_b}: {hits:?}");
            let hit = &hits[0];
            assert_eq!(hit.stub_peaks, 4);
            assert!(hit.precursor_ppm.abs() < 1.0, "ppm {}", hit.precursor_ppm);
            assert_eq!(
                pair_set(&db, hit),
                vec![("GLEKVSTAAMQR".to_string(), site_a), ("TDYHFPNEWKLIR".to_string(), site_b)]
            );
        }

        // DSSO-like doublets on both peptides are not cliXlink: the tagged arm
        // (+163.06 / +213.05) is missing
        let mut ions = arm_ions(&a, &db.modifications, site_a, &arms[0]);
        ions.extend(arm_ions(&b, &db.modifications, site_b, &arms[0]));
        for p in [&a, &b] {
            ions.push((Kind::B, p.monoisotopic + arms[0].short));
            ions.push((Kind::B, p.monoisotopic + arms[0].long));
        }
        assert!(xl.score(&spectrum(precursor, 4, &ions)).is_empty());
    }

    /// Ions of a DSSO loop-link opened in the collision cell: the first site
    /// keeps the short stub, the second the long one
    fn opened_loop(p: &Peptide, mods: &Modifications, first: usize, second: usize, cfg: &CrosslinkSettings) -> Vec<(Kind, f32)> {
        let s = cfg.stubs().unwrap();
        let short = ArmStubs { short: s.short, long: s.short, alt: vec![] };
        let long = ArmStubs { short: s.long, long: s.long, alt: vec![] };
        let (mut all, _) = cleaved_loop_ions(p, mods, &[Kind::B, Kind::Y], first, second, &short, &long, cfg.linker_mass());
        all.dedup();
        all
    }

    #[test]
    fn cleaved_loop_ions_follow_the_ring() {
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let db = database(vec![l.clone()]);
        let cfg = dsso();
        let arm = &cfg.stubs().unwrap().arms()[0];
        let (all, ring) = cleaved_loop_ions(&l, &db.modifications, &[Kind::B, Kind::Y], 9, 18, arm, arm, cfg.linker_mass());
        // b10..b18 and y9..y17 lie inside the ring (9 + 9 positions), three stubs each
        assert_eq!(ring.len(), 18 * 3);
        // spanning ions: the linker (alkene + sulfenic acid) or alkene + thiol
        let b19 = IonSeries::new(&l, Kind::B, &db.modifications).nth(18).unwrap().monoisotopic_mass;
        // b19 with each stub combination (b20 = b19 + G is 57 Da further out)
        let spanning: Vec<f32> = all
            .iter()
            .filter(|(k, m)| *k == Kind::B && *m - b19 > 100.0 && *m - b19 < 160.0)
            .map(|(_, m)| m - b19)
            .collect();
        assert_eq!(spanning.len(), 2, "{spanning:?}");
        assert!(spanning.iter().any(|d| (d - cfg.linker_mass()).abs() < 1e-3));
        assert!(spanning.iter().any(|d| (d - (54.01056 + 85.98264)).abs() < 1e-3));
    }

    #[test]
    fn finds_cleavable_loop_link() {
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = dsso();
        let xl = CrosslinkScorer::new(&sc, &cfg);

        let ions = opened_loop(&l, &db.modifications, 9, 18, &cfg);
        let hits = xl.score(&spectrum(l.monoisotopic + cfg.linker_mass(), 3, &ions));
        assert_eq!(hits.len(), 1, "{hits:?}");
        let hit = &hits[0];
        assert_eq!(hit.kind, LinkKind::Loop);
        assert_eq!(hit.class, PairClass::TT);
        assert_eq!((hit.alpha_site, hit.beta_site), (9, 18));
        assert_eq!(String::from_utf8(db[hit.alpha].sequence.to_vec()).unwrap(), "AEFGHDSTWKLMNPQSTVKGYEDFAR");
        assert!(hit.alpha_linked >= 9, "ring ions {}", hit.alpha_linked);
        assert!(hit.precursor_ppm.abs() < 1.0);

        // switched off: no loop-links
        let off = CrosslinkSettings { loop_links: false, ..dsso() };
        assert!(CrosslinkScorer::new(&sc, &off)
            .score(&spectrum(l.monoisotopic + cfg.linker_mass(), 3, &ions))
            .is_empty());
    }

    #[test]
    fn cleavable_loop_link_needs_ring_ions() {
        // the ring never opened (or another +158 Da modification): only ions
        // outside the ring and spanning it, none that only an opened loop gives
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = dsso();
        let closed = chain_ions(
            &l,
            &db.modifications,
            &[Kind::B, Kind::Y],
            Link::Loop { first: 9, second: 18, shift: cfg.linker_mass() },
        );
        let query = spectrum(l.monoisotopic + cfg.linker_mass(), 3, &closed);
        assert!(CrosslinkScorer::new(&sc, &cfg).score(&query).is_empty());

        // nor is a linear peptide spectrum at the loop-link's precursor mass
        let linear = chain_ions(&l, &db.modifications, &[Kind::B, Kind::Y], Link::Single { site: 0, shift: 0.0 });
        let query = spectrum(l.monoisotopic + cfg.linker_mass(), 3, &linear);
        assert!(CrosslinkScorer::new(&sc, &cfg).score(&query).is_empty());
    }

    /// Ions of one peptide of a multivalent species: `groups` are the
    /// residues each group of other peptides hangs on, and the group's mass.
    /// An ion holding only some of a group's residues does not come apart.
    fn species_ions(p: &Peptide, mods: &Modifications, groups: &[(&[usize], f32)]) -> Vec<(Kind, f32)> {
        let mut out = Vec::new();
        for kind in [Kind::B, Kind::Y] {
            for (idx, ion) in IonSeries::new(p, kind, mods).enumerate() {
                let contains = |s: usize| if kind == Kind::B { idx >= s } else { idx < s };
                let mut mass = ion.monoisotopic_mass;
                let mut apart = true;
                for (sites, shift) in groups {
                    let held = sites.iter().filter(|&&s| contains(s)).count();
                    if held == sites.len() {
                        mass += shift;
                    } else if held > 0 {
                        apart = false;
                    }
                }
                if apart {
                    out.push((kind, mass));
                }
            }
        }
        out
    }

    fn multivalent(n: u8) -> CrosslinkSettings {
        CrosslinkSettings { multivalent: Some(n), ..Default::default() }
    }

    fn sites_of(db: &IndexedDatabase, s: &Species) -> Vec<(String, Vec<u16>)> {
        let mut out: Vec<(String, Vec<u16>)> = (0..s.peptides.len())
            .map(|x| {
                let mut sites: Vec<u16> = s
                    .links
                    .iter()
                    .flat_map(|&(a, sa, b, sb)| [(a, sa), (b, sb)])
                    .filter(|&(p, _)| p as usize == x)
                    .map(|(_, site)| site)
                    .collect();
                sites.sort_unstable();
                (String::from_utf8(db[s.peptides[x]].sequence.to_vec()).unwrap(), sites)
            })
            .collect();
        out.sort();
        out
    }

    #[test]
    fn finds_doubly_linked_pair() {
        // a2b: two DSS links between the same two peptides (K10, K19 on a; K9, K14 on b)
        let a = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEKWLIGKSTPR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = multivalent(2);
        let mods = &db.modifications;
        let mut ions = species_ions(&a, mods, &[(&[9, 18], b.monoisotopic + 2.0 * DSS)]);
        ions.extend(species_ions(&b, mods, &[(&[8, 13], a.monoisotopic + 2.0 * DSS)]));
        let query = spectrum(a.monoisotopic + b.monoisotopic + 2.0 * DSS, 4, &ions);

        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let hit = &hits[0];
        assert_eq!(hit.kind, LinkKind::Multi);
        assert_eq!(hit.class, PairClass::TT);
        assert!(hit.precursor_ppm.abs() < 1.0);
        let s = hit.species.as_ref().unwrap();
        assert_eq!(s.topology(), "a2b");
        assert_eq!(
            sites_of(&db, s),
            vec![("AEFGHDSTWKLMNPQSTVKGYEDFAR".into(), vec![9, 18]), ("TDYHFPNEKWLIGKSTPR".into(), vec![8, 13])]
        );
        assert!(s.linked.iter().all(|&l| l >= cfg.min_linked_peaks));

        // off by default: a two-linker species is not looked for
        assert!(CrosslinkScorer::new(&sc, &CrosslinkSettings::default()).score(&query).is_empty());
    }

    #[test]
    fn finds_three_peptide_chain() {
        // a1b1c: a (K4) – b (K10) and b (K19) – c (K10)
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_B", Position::Internal);
        let c = peptide("TDYHFPNEWKLIR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        targets.extend([a.clone(), b.clone(), c.clone()]);
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = multivalent(2);
        let mods = &db.modifications;
        let (ma, mb, mc) = (a.monoisotopic, b.monoisotopic, c.monoisotopic);
        let mut ions = species_ions(&a, mods, &[(&[3], mb + mc + 2.0 * DSS)]);
        ions.extend(species_ions(&b, mods, &[(&[9], ma + DSS), (&[18], mc + DSS)]));
        ions.extend(species_ions(&c, mods, &[(&[9], ma + mb + 2.0 * DSS)]));
        let query = spectrum(ma + mb + mc + 2.0 * DSS, 4, &ions);

        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let s = hits[0].species.as_ref().unwrap();
        assert_eq!(hits[0].kind, LinkKind::Multi);
        assert_eq!(s.peptides.len(), 3);
        assert_eq!(s.links.len(), 2);
        // b in the middle: a chain of three distinct peptides
        assert_eq!(s.topology(), "a1b1c");
        assert_eq!(
            sites_of(&db, s),
            vec![
                ("AEFGHDSTWKLMNPQSTVKGYEDFAR".into(), vec![9, 18]),
                ("GLEKVSTAAMQR".into(), vec![3]),
                ("TDYHFPNEWKLIR".into(), vec![9]),
            ]
        );
    }

    #[test]
    fn multivalent_search_keeps_plain_pairs() {
        // an ordinary crosslink stays a pair with the multivalent search on
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = multivalent(3);
        let query = pair_spectrum(&db, &a, &b, 3, 9);
        let hits = CrosslinkScorer::new(&sc, &cfg).score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].kind, LinkKind::Inter);
    }

    #[test]
    fn species_topology_names() {
        let s = |peptides: &[u32], links: &[(u8, u8)]| Species {
            peptides: peptides.iter().map(|&p| PeptideIx(p)).collect(),
            links: links.iter().map(|&(a, b)| (a, 0, b, 0)).collect(),
            ..Default::default()
        };
        assert_eq!(s(&[1, 2], &[(0, 1), (0, 1)]).topology(), "a2b");
        assert_eq!(s(&[1, 1], &[(0, 1), (0, 1)]).topology(), "a2a");
        assert_eq!(s(&[1, 1, 2], &[(0, 1), (1, 2)]).topology(), "a1a1b");
        assert_eq!(s(&[1, 2, 2], &[(0, 1), (1, 2)]).topology(), "a1b1b");
        assert_eq!(s(&[5, 6, 7], &[(0, 1), (1, 2), (1, 2)]).topology(), "a1b2c");
        // the chain is walked from an end and lettered in that order, whatever
        // the order of the peptides
        assert_eq!(s(&[5, 6, 7], &[(0, 2), (1, 2)]).topology(), "a1b1c");
        assert_eq!(s(&[1, 2, 3, 4], &[(0, 1), (1, 2), (1, 3)]).topology(), "a1b,b1c,b1d");
    }

    #[test]
    fn multivalent_fdr_and_settings() {
        // two distinct peptides: each decoy species is 1/3 false target, as
        // (TD + DD) / 3 for pairs
        let (t, d) = ((false, 2), (true, 2));
        let q = q_multivalent(&[t, t, t, d, t, d, t, d]);
        assert_eq!(q[0], 0.0);
        assert!((q[7] - 1.0 / 5.0).abs() < 1e-6, "{q:?}");
        // three distinct peptides: 1/7 each; copies of one peptide (a2a): 1 each
        assert!((q_multivalent(&[(false, 3), (true, 3)])[1] - 1.0 / 7.0).abs() < 1e-6);
        assert_eq!(q_multivalent(&[(false, 1), (true, 1)])[1], 1.0);
        // many all-decoy species never push the estimate below zero
        let q = q_multivalent(&[t, (true, 2), (true, 2), (true, 2), t]);
        assert!(q.iter().all(|&v| v > 0.0 || v == 0.0) && q[4] > 0.4, "{q:?}");
        assert!(multivalent(2).validate().is_ok());
        assert!(multivalent(4).validate().is_ok());
        assert!(multivalent(5).validate().unwrap_err().contains("2 to 4"));
        // MS-cleavable linkers too
        assert!(CrosslinkSettings { multivalent: Some(3), ..dsso() }.validate().is_ok());
        let cfg: CrosslinkSettings = serde_json::from_str(r#"{"multivalent": 3}"#).unwrap();
        assert_eq!(cfg.multivalent, Some(3));
        let off: CrosslinkSettings = serde_json::from_str("{}").unwrap();
        assert_eq!(off.multivalent, None);
    }

    /// Ions of one peptide of a DSSO species whose linkers all broke: each
    /// link residue keeps the stub given for it, and an ion carries the stubs
    /// of the residues it holds
    fn cleaved_species_ions(p: &Peptide, mods: &Modifications, stubs: &[(usize, f32)]) -> Vec<(Kind, f32)> {
        let mut out = Vec::new();
        for kind in [Kind::B, Kind::Y] {
            for (idx, ion) in IonSeries::new(p, kind, mods).enumerate() {
                let contains = |s: usize| if kind == Kind::B { idx >= s } else { idx < s };
                let shift: f32 = stubs.iter().filter(|(s, _)| contains(*s)).map(|(_, m)| m).sum();
                out.push((kind, ion.monoisotopic_mass + shift));
            }
        }
        out
    }

    #[test]
    fn finds_cleavable_doubly_linked_pair() {
        // a2b with DSSO: each link breaks into alkene (A) on one side, sulfenic
        // acid (S) on the other
        let a = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEKWLIGKSTPR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings { multivalent: Some(2), ..dsso() };
        let s = cfg.stubs().unwrap();
        let mods = &db.modifications;
        let mut ions = cleaved_species_ions(&a, mods, &[(9, s.short), (18, s.long)]);
        ions.extend(cleaved_species_ions(&b, mods, &[(8, s.long), (13, s.short)]));
        let fragments = ions.clone();
        // the free peptides with both their stubs: a triplet member pair for a, one for b
        ions.push((Kind::B, a.monoisotopic + s.short + s.long));
        ions.push((Kind::B, a.monoisotopic + 2.0 * s.long));
        ions.push((Kind::B, b.monoisotopic + s.short + s.long));
        let precursor = a.monoisotopic + b.monoisotopic + 2.0 * cfg.linker_mass();

        let hits = CrosslinkScorer::new(&sc, &cfg).score(&spectrum(precursor, 4, &ions));
        assert_eq!(hits.len(), 1, "{hits:?}");
        let hit = &hits[0];
        assert_eq!(hit.kind, LinkKind::Multi);
        assert_eq!(hit.class, PairClass::TT);
        assert!(hit.stub_peaks >= 3, "stub peaks {}", hit.stub_peaks);
        let sp = hit.species.as_ref().unwrap();
        assert_eq!(sp.topology(), "a2b");
        assert_eq!(
            sites_of(&db, sp),
            vec![("AEFGHDSTWKLMNPQSTVKGYEDFAR".into(), vec![9, 18]), ("TDYHFPNEKWLIGKSTPR".into(), vec![8, 13])]
        );

        // the same fragments without any peptide + stubs peak: not reported
        assert!(CrosslinkScorer::new(&sc, &cfg).score(&spectrum(precursor, 4, &fragments)).is_empty());
    }

    #[test]
    fn finds_cleavable_three_peptide_chain() {
        // a1b1c with DSSO: a (K4) – b (K10), b (K19) – c (K10)
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_B", Position::Internal);
        let c = peptide("TDYHFPNEWKLIR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        targets.extend([a.clone(), b.clone(), c.clone()]);
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings { multivalent: Some(2), ..dsso() };
        let s = cfg.stubs().unwrap();
        let mods = &db.modifications;
        let (ma, mb, mc, l) = (a.monoisotopic, b.monoisotopic, c.monoisotopic, cfg.linker_mass());
        let mut ions = cleaved_species_ions(&a, mods, &[(3, s.short)]);
        ions.extend(cleaved_species_ions(&b, mods, &[(9, s.long), (18, s.short)]));
        ions.extend(cleaved_species_ions(&c, mods, &[(9, s.long)]));
        // free peptides with their stubs (a doublet for a)
        ions.push((Kind::B, ma + s.short));
        ions.push((Kind::B, ma + s.long));
        ions.push((Kind::B, mb + s.long + s.short));
        ions.push((Kind::B, mc + s.long));
        // only one linker broken: b1c with b's stub, a1b with b's stub
        ions.push((Kind::B, mb + mc + l + s.long));
        ions.push((Kind::B, ma + mb + l + s.short));

        let hits = CrosslinkScorer::new(&sc, &cfg).score(&spectrum(ma + mb + mc + 2.0 * l, 4, &ions));
        assert_eq!(hits.len(), 1, "{hits:?}");
        let sp = hits[0].species.as_ref().unwrap();
        assert_eq!(sp.topology(), "a1b1c");
        assert!(sp.topology_peaks >= 2, "topology peaks {}", sp.topology_peaks);
        assert_eq!(
            sites_of(&db, sp),
            vec![
                ("AEFGHDSTWKLMNPQSTVKGYEDFAR".into(), vec![9, 18]),
                ("GLEKVSTAAMQR".into(), vec![3]),
                ("TDYHFPNEWKLIR".into(), vec![9]),
            ]
        );
        // b sits in the middle: it is linked to both a and c
        let middle = sp.peptides.iter().position(|&ix| db[ix].sequence.len() == 26).unwrap() as u8;
        assert!(sp.links.iter().all(|&(x, _, y, _)| x == middle || y == middle));
    }

    #[test]
    fn cleavable_search_needs_the_doublets() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let cfg = dsso();
        let stubs = cfg.stubs().unwrap();
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let xl = CrosslinkScorer::new(&sc, &cfg);

        // good fragment ions, but no stub-peptide doublets
        let mut ions = stubbed_ions(&a, &db.modifications, 3, &stubs);
        ions.extend(stubbed_ions(&b, &db.modifications, 9, &stubs));
        let precursor = a.monoisotopic + b.monoisotopic + cfg.linker_mass();
        let query = spectrum(precursor, 4, &ions);
        assert!(xl.score(&query).is_empty());

        // one peptide's doublet is enough: the partner's mass follows from
        // the precursor, and its own stub peaks are evidence, not a condition
        let mut partial = ions.clone();
        partial.push((Kind::B, a.monoisotopic + stubs.short));
        partial.push((Kind::B, a.monoisotopic + stubs.long));
        let hits = xl.score(&spectrum(precursor, 4, &partial));
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].stub_peaks, 2, "the doublet, nothing of the partner");
        assert_eq!(pair_set(&db, &hits[0]), vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 9)]);

        // ... unless both peptides' doublets are asked for
        let strict_cfg = CrosslinkSettings { require_complete_doublets: true, ..dsso() };
        let strict = CrosslinkScorer::new(&sc, &strict_cfg);
        assert!(strict.score(&spectrum(precursor, 4, &partial)).is_empty());
        let mut complete = partial.clone();
        complete.push((Kind::B, b.monoisotopic + stubs.short));
        complete.push((Kind::B, b.monoisotopic + stubs.long));
        let hits = strict.score(&spectrum(precursor, 4, &complete));
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].stub_peaks, 4);

        // a single stub peak of a peptide is no doublet
        let mut single = ions.clone();
        single.push((Kind::B, a.monoisotopic + stubs.short));
        single.push((Kind::B, b.monoisotopic + stubs.long));
        assert!(xl.score(&spectrum(precursor, 4, &single)).is_empty());
    }

    /// DSSO's sulfenic acid stub loses water to the thiol: the alkene + thiol
    /// doublet (31.97 apart) finds the pair where alkene + sulfenic acid is absent
    #[test]
    fn finds_cleavable_crosslink_by_its_alkene_thiol_doublet() {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let cfg = dsso();
        let stubs = cfg.stubs().unwrap();
        let thiol = stubs.alt[0];
        assert!((thiol - stubs.short - 31.97208).abs() < 1e-3);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let xl = CrosslinkScorer::new(&sc, &cfg);
        let precursor = a.monoisotopic + b.monoisotopic + cfg.linker_mass();

        let mut ions = stubbed_ions(&a, &db.modifications, 3, &stubs);
        ions.extend(stubbed_ions(&b, &db.modifications, 9, &stubs));
        // the first peptide as alkene and thiol; the second as thiol only
        ions.push((Kind::B, a.monoisotopic + stubs.short));
        ions.push((Kind::B, a.monoisotopic + thiol));
        ions.push((Kind::B, b.monoisotopic + thiol));
        let hits = xl.score(&spectrum(precursor, 4, &ions));
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].stub_peaks, 3, "the doublet and the partner's thiol");
        assert_eq!(hits[0].class, PairClass::TT);
        assert!(hits[0].precursor_ppm.abs() < 1.0);
        assert_eq!(pair_set(&db, &hits[0]), vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 9)]);
    }

    /// The partner's mass comes from the precursor, whose error (in Da) is
    /// large against a small partner: a precursor 8 ppm off still finds it
    #[test]
    fn cleavable_partner_window_follows_the_precursor() {
        let a = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_A", Position::Internal);
        let b = peptide("ELLKR", "PROT_B", Position::Internal);
        let cfg = dsso();
        let stubs = cfg.stubs().unwrap();
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let loose = CrosslinkSettings { min_chain_peaks: 2, ..cfg.clone() };
        let xl = CrosslinkScorer::new(&sc, &loose);
        let exact = a.monoisotopic + b.monoisotopic + cfg.linker_mass();
        // 8 ppm of the precursor is about 45 ppm of the small peptide
        let off = exact * (1.0 + 8e-6);
        assert!((off - exact) / b.monoisotopic * 1e6 > 30.0);
        let mut ions = stubbed_ions(&a, &db.modifications, 9, &stubs);
        ions.extend(stubbed_ions(&b, &db.modifications, 3, &stubs));
        ions.push((Kind::B, a.monoisotopic + stubs.short));
        ions.push((Kind::B, a.monoisotopic + stubs.long));
        ions.push((Kind::B, b.monoisotopic + stubs.short));
        let hits = xl.score(&spectrum(off, 4, &ions));
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert!((hits[0].precursor_ppm - 8.0).abs() < 1.0, "{}", hits[0].precursor_ppm);
        assert_eq!(hits[0].stub_peaks, 3);
        // beyond the precursor tolerance (10 ppm here) there is no match
        assert!(xl.score(&spectrum(exact * (1.0 + 14e-6), 4, &ions)).is_empty());
    }

    fn kernel_for(db: &IndexedDatabase, cfg: &CrosslinkSettings) -> crate::crosslink_kernel::CpuKernel {
        crate::crosslink_kernel::CpuKernel::new(crate::crosslink_kernel::IonTable::build(db, |p| cfg.link_sites(p)))
    }

    fn pair_set(db: &IndexedDatabase, hit: &CrosslinkMatch) -> Vec<(String, usize)> {
        let seq = |ix: PeptideIx| String::from_utf8(db[ix].sequence.to_vec()).unwrap();
        let mut v = vec![(seq(hit.alpha), hit.alpha_site as usize)];
        if let Some(b) = hit.beta {
            v.push((seq(b), hit.beta_site as usize));
        }
        v.sort();
        v
    }

    /// Fixture: a pair-link spectrum over a 400-peptide distractor database
    fn pair_fixture() -> (IndexedDatabase, Peptide, Peptide) {
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        (database(targets), a, b)
    }

    /// A database whose proteins are split in two crosslink databases:
    /// `(protein, DATABASE_1 and/or DATABASE_2)`; others (the distractors) in neither
    fn database_split(targets: Vec<Peptide>, groups: &[(&str, u8)]) -> IndexedDatabase {
        let mut all = Vec::new();
        for t in targets {
            all.push(t.reverse());
            all.push(t);
        }
        Parameters::reorder_peptides(&mut all);
        let mut params = Builder { fasta: Some("unused.fasta".into()), ..Default::default() }.make_parameters().unwrap();
        params.database_groups =
            Some(std::sync::Arc::new(groups.iter().map(|&(p, g)| (std::sync::Arc::<str>::from(p), g)).collect()));
        params.build_from_peptides(all)
    }

    fn expected_pair(x: &Peptide, sx: usize, y: &Peptide, sy: usize) -> Vec<(String, usize)> {
        let seq = |p: &Peptide| String::from_utf8(p.sequence.to_vec()).unwrap();
        let mut v = vec![(seq(x), sx), (seq(y), sy)];
        v.sort();
        v
    }

    #[test]
    fn two_databases_link_only_across() {
        use crate::database::{DATABASE_1, DATABASE_2};
        let (_, a, b) = pair_fixture();
        let c = peptide("AKCDKEFRQLMNR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        targets.extend([a.clone(), b.clone(), c.clone()]);
        let cfg = CrosslinkSettings::default();
        // A in Database 1; B and C in Database 2
        let db = database_split(
            targets.clone(),
            &[("PROT_A", DATABASE_1), ("PROT_B", DATABASE_2), ("PROT_C", DATABASE_2)],
        );
        assert!(db.two_databases());
        let sc = scorer(&db);
        let kernel = kernel_for(&db, &cfg);
        let cpu = CrosslinkScorer::new(&sc, &cfg);
        let reflect = CrosslinkScorer::new(&sc, &cfg).with_kernel(Some(&kernel));
        for (x, y, sx, sy, found) in
            [(&a, &b, 3, 9, true), (&a, &c, 3, 4, true), (&b, &c, 9, 1, false), (&c, &c, 1, 4, false)]
        {
            let q = pair_spectrum(&db, x, y, sx, sy);
            let expected = expected_pair(x, sx, y, sy);
            for (backend, hits) in [("cpu", cpu.score(&q)), ("reflect", reflect.score(&q))] {
                assert_eq!(hits.iter().any(|h| pair_set(&db, h) == expected), found, "{backend} {expected:?}: {hits:?}");
                // nothing within one database, whatever was found instead
                assert!(
                    hits.iter().filter(|h| h.beta.is_some()).all(|h| db.cross_database(h.alpha, h.beta.unwrap())),
                    "{backend}: {hits:?}"
                );
            }
        }

        // C in both databases: it links to B, and to itself
        let db = database_split(
            targets,
            &[("PROT_A", DATABASE_1), ("PROT_B", DATABASE_2), ("PROT_C", DATABASE_1 | DATABASE_2)],
        );
        let sc = scorer(&db);
        let cpu = CrosslinkScorer::new(&sc, &cfg);
        for (x, y, sx, sy) in [(&b, &c, 9, 1), (&c, &c, 1, 4)] {
            let expected: Vec<String> = expected_pair(x, sx, y, sy).into_iter().map(|(p, _)| p).collect();
            let hits = cpu.score(&pair_spectrum(&db, x, y, sx, sy));
            // the peptides (a homodimer's two sites may be told apart either way)
            let peptides = |h: &CrosslinkMatch| pair_set(&db, h).into_iter().map(|(p, _)| p).collect::<Vec<_>>();
            assert!(hits.iter().any(|h| peptides(h) == expected), "{expected:?}: {hits:?}");
        }
    }

    #[test]
    fn two_databases_drop_loop_links() {
        use crate::database::{DATABASE_1, DATABASE_2};
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database_split(targets, &[("PROT_L", DATABASE_1 | DATABASE_2)]);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let ions = chain_ions(&l, &db.modifications, &[Kind::B, Kind::Y], Link::Loop { first: 9, second: 18, shift: DSS });
        let hits = CrosslinkScorer::new(&sc, &cfg).score(&spectrum(l.monoisotopic + DSS, 3, &ions));
        assert!(!hits.iter().any(|h| h.kind == LinkKind::Loop), "{hits:?}");
    }

    #[test]
    fn two_databases_cleavable_pairs_only_across() {
        use crate::database::{DATABASE_1, DATABASE_2};
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let cfg = dsso();
        let stubs = cfg.stubs().unwrap();
        let mut targets = distractors(400);
        targets.extend([a.clone(), b.clone()]);
        for (b_group, found) in [(DATABASE_2, true), (DATABASE_1, false)] {
            let db = database_split(targets.clone(), &[("PROT_A", DATABASE_1), ("PROT_B", b_group)]);
            let sc = scorer(&db);
            let mut ions = stubbed_ions(&a, &db.modifications, 3, &stubs);
            ions.extend(stubbed_ions(&b, &db.modifications, 9, &stubs));
            for p in [&a, &b] {
                ions.push((Kind::B, p.monoisotopic + stubs.short));
                ions.push((Kind::B, p.monoisotopic + stubs.long));
            }
            let precursor = a.monoisotopic + b.monoisotopic + cfg.linker_mass();
            let hits = CrosslinkScorer::new(&sc, &cfg).score(&spectrum(precursor, 4, &ions));
            let expected = expected_pair(&a, 3, &b, 9);
            assert_eq!(hits.iter().any(|h| pair_set(&db, h) == expected), found, "B in {b_group}: {hits:?}");
        }
    }

    #[test]
    fn two_databases_multivalent_needs_one_link_across() {
        use crate::database::{DATABASE_1, DATABASE_2};
        // a1b1c with DSSO: a (K4) - b (K10), b (K19) - c (K10)
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_B", Position::Internal);
        let c = peptide("TDYHFPNEWKLIR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        targets.extend([a.clone(), b.clone(), c.clone()]);
        let cfg = CrosslinkSettings { multivalent: Some(2), ..dsso() };
        let s = cfg.stubs().unwrap();
        // a-b crosses and b-c stays in one database: kept; all three in one: not searched
        for (groups, found) in [
            ([DATABASE_1, DATABASE_2, DATABASE_2], true),
            ([DATABASE_2, DATABASE_2, DATABASE_1], true),
            ([DATABASE_2, DATABASE_2, DATABASE_2], false),
        ] {
            let db = database_split(
                targets.clone(),
                &[("PROT_A", groups[0]), ("PROT_B", groups[1]), ("PROT_C", groups[2])],
            );
            let sc = scorer(&db);
            let mods = &db.modifications;
            let (ma, mb, mc, l) = (a.monoisotopic, b.monoisotopic, c.monoisotopic, cfg.linker_mass());
            let mut ions = cleaved_species_ions(&a, mods, &[(3, s.short)]);
            ions.extend(cleaved_species_ions(&b, mods, &[(9, s.long), (18, s.short)]));
            ions.extend(cleaved_species_ions(&c, mods, &[(9, s.long)]));
            ions.push((Kind::B, ma + s.short));
            ions.push((Kind::B, ma + s.long));
            ions.push((Kind::B, mb + s.long + s.short));
            ions.push((Kind::B, mc + s.long));
            ions.push((Kind::B, mb + mc + l + s.long));
            ions.push((Kind::B, ma + mb + l + s.short));
            let hits = CrosslinkScorer::new(&sc, &cfg).score(&spectrum(ma + mb + mc + 2.0 * l, 4, &ions));
            let chain = hits.iter().any(|h| h.species.as_ref().is_some_and(|sp| sp.topology() == "a1b1c"));
            assert_eq!(chain, found, "{groups:?}: {hits:?}");
        }
    }

    fn pair_spectrum(db: &IndexedDatabase, a: &Peptide, b: &Peptide, sa: usize, sb: usize) -> ProcessedSpectrum {
        let kinds = [Kind::B, Kind::Y];
        let mut ions = chain_ions(a, &db.modifications, &kinds, Link::Single { site: sa, shift: b.monoisotopic + DSS });
        ions.extend(chain_ions(b, &db.modifications, &kinds, Link::Single { site: sb, shift: a.monoisotopic + DSS }));
        spectrum(a.monoisotopic + b.monoisotopic + DSS, 3, &ions)
    }

    /// A uniformly 15N-labelled protein (A) crosslinked to an unlabelled one
    /// (B): A's labelled lysine still links, the pair is found by both
    /// backends, and the labels add every nitrogen's shift to A's ions
    #[test]
    fn labelled_protein_crosslinks_to_an_unlabelled_one() {
        let params = Builder {
            fasta: Some("unused.fasta".into()),
            labelled_proteins: Some(crate::labelled::LabelledProteins {
                proteins: [("PROT_A".to_string(), crate::labelled::Isotope::N15)].into(),
                include_unlabelled: false,
            }),
            ..Default::default()
        }
        .make_parameters()
        .unwrap();
        let labels = params.protein_labels.clone().unwrap();
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let mut all = Vec::new();
        for t in targets {
            for state in labels.states(t) {
                all.push(state.reverse());
                all.push(state);
            }
        }
        Parameters::reorder_peptides(&mut all);
        let db = params.build_from_peptides(all);
        let heavy_a = labels.states(a.clone()).pop().unwrap();
        assert_eq!(labels.isotope(&heavy_a), Some(crate::labelled::Isotope::N15));
        let n: u32 = b"GLEKVSTAAMQR".iter().map(|&r| crate::labelled::atoms(r).unwrap().1 as u32).sum();
        assert!((heavy_a.monoisotopic - a.monoisotopic - n as f32 * crate::labelled::N15).abs() < 2e-3);
        // only the labelled form of A is searched (include_unlabelled off)
        assert!(!db.peptides.iter().any(|p| !p.decoy && p.sequence.as_ref() == b"GLEKVSTAAMQR" && labels.isotope(p).is_none()));

        let cfg = CrosslinkSettings { labels: db.isotope_mods(), ..Default::default() };
        assert_eq!(cfg.link_sites(&heavy_a), vec![3], "the labelled K is a link site");
        let sc = scorer(&db);
        let query = pair_spectrum(&db, &heavy_a, &b, 3, 9);
        for kernel in [None, Some(kernel_for(&db, &cfg))] {
            let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(kernel.as_ref().map(|k| k as &dyn ChainKernel));
            let hits = xl.score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            let m = &hits[0];
            assert_eq!(pair_set(&db, m), vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 9)]);
            let label = |ix: PeptideIx| db.isotope_label(ix);
            let mut found = [label(m.alpha), m.beta.and_then(label)];
            found.sort();
            assert_eq!(found, [None, Some(crate::labelled::Isotope::N15)]);
        }
    }

    /// SILAC duplex: the pair fixture's peptides in both states, over the
    /// distractors; the crosslink settings know the labels
    fn silac_fixture(mixed: bool) -> (IndexedDatabase, CrosslinkSettings, Peptide, Peptide, Peptide, Peptide) {
        let params = Builder {
            fasta: Some("unused.fasta".into()),
            silac: Some(crate::silac::SilacSettings {
                channels: vec![crate::silac::SilacChannel {
                    name: "heavy".into(),
                    labels: [("K".to_string(), 8.014199), ("R".to_string(), 10.008269)].into(),
                }],
                mixed_crosslinks: mixed,
                ..Default::default()
            }),
            ..Default::default()
        }
        .make_parameters()
        .unwrap();
        let labels = params.labels.clone().unwrap();
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        let mut all = Vec::new();
        for t in targets {
            for state in labels.states(t) {
                all.push(state.reverse());
                all.push(state);
            }
        }
        Parameters::reorder_peptides(&mut all);
        let db = params.build_from_peptides(all);
        let heavy = |p: &Peptide| labels.states(p.clone()).pop().unwrap();
        let (ha, hb) = (heavy(&a), heavy(&b));
        let cfg = CrosslinkSettings { labels: labels.label_ids(), ..Default::default() };
        (db, cfg, a, b, ha, hb)
    }

    /// A heavy lysine still reacts: a heavy-heavy crosslink is found, linked
    /// through the labelled K of each peptide
    #[test]
    fn silac_heavy_lysines_link() {
        let (db, cfg, _, _, ha, hb) = silac_fixture(false);
        assert_eq!(cfg.link_sites(&ha), vec![3], "the heavy K is a link site, the C-terminal R is not");
        let sc = scorer(&db);
        let query = pair_spectrum(&db, &ha, &hb, 3, 9);
        for kernel in [None, Some(kernel_for(&db, &cfg))] {
            let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(kernel.as_ref().map(|k| k as &dyn ChainKernel));
            let hits = xl.score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            let m = &hits[0];
            assert_eq!((db.silac_channel(m.alpha), m.beta.and_then(|b| db.silac_channel(b))), (Some(1), Some(1)));
            assert_eq!(pair_set(&db, m), vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 9)]);
        }
    }

    /// A crosslink pairs peptides of one channel: light A with heavy B is not
    /// a candidate, unless mixed crosslinks are allowed
    #[test]
    fn silac_pairs_share_a_channel() {
        for mixed in [false, true] {
            let (db, cfg, a, _, _, hb) = silac_fixture(mixed);
            let light_a = db.peptides.iter().find(|p| !p.decoy && p.sequence.as_ref() == a.sequence.as_ref() && db.silac.as_ref().unwrap().channel(p) == Some(0)).unwrap().clone();
            let sc = scorer(&db);
            let xl = CrosslinkScorer::new(&sc, &cfg);
            let hits = xl.score(&pair_spectrum(&db, &light_a, &hb, 3, 9));
            let mixed_pair = hits.iter().any(|m| {
                let channels = (db.silac_channel(m.alpha), m.beta.and_then(|b| db.silac_channel(b)));
                pair_set(&db, m).len() == 2 && channels.0 != channels.1
            });
            assert_eq!(mixed_pair, mixed, "mixed {mixed}: {hits:?}");
            assert!(db.same_silac_channel(&[]) && (mixed || !hits.iter().any(|m| m.beta.is_some() && !db.same_silac_channel(&[m.alpha, m.beta.unwrap()]))));
        }
    }

    #[test]
    fn reflect_finds_inter_peptide_link() {
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let kernel = kernel_for(&db, &cfg);
        let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(Some(&kernel));
        let hits = xl.score(&pair_spectrum(&db, &a, &b, 3, 9));
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].kind, LinkKind::Inter);
        assert_eq!(hits[0].class, PairClass::TT);
        assert!(hits[0].precursor_ppm.abs() < 1.0);
        assert_eq!(
            pair_set(&db, &hits[0]),
            vec![("GLEKVSTAAMQR".to_string(), 3), ("TDYHFPNEWKLIR".to_string(), 9)]
        );
    }

    #[test]
    fn reflect_agrees_with_cpu_backend() {
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let kernel = kernel_for(&db, &cfg);
        let cpu = CrosslinkScorer::new(&sc, &cfg);
        let reflect = CrosslinkScorer::new(&sc, &cfg).with_kernel(Some(&kernel));

        // a few different true links, including a homodimer-style self pair
        let c = peptide("AKCDKEFRQLMNR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        for p in [&a, &b, &c] {
            targets.push(p.clone());
        }
        let db2 = database(targets);
        let sc2 = scorer(&db2);
        let kernel2 = kernel_for(&db2, &cfg);
        let cpu2 = CrosslinkScorer::new(&sc2, &cfg);
        let reflect2 = CrosslinkScorer::new(&sc2, &cfg).with_kernel(Some(&kernel2));
        let _ = (&cpu, &reflect);

        for (x, y, sx, sy) in [(&a, &b, 3, 9), (&b, &c, 9, 1), (&a, &c, 3, 4), (&c, &c, 1, 4)] {
            let q = pair_spectrum(&db2, x, y, sx, sy);
            let (h_cpu, h_ref) = (cpu2.score(&q), reflect2.score(&q));
            assert_eq!(h_cpu.len(), 1, "cpu found nothing for {sx},{sy}");
            assert_eq!(h_ref.len(), 1, "reflect found nothing for {sx},{sy}");
            assert_eq!(pair_set(&db2, &h_cpu[0]), pair_set(&db2, &h_ref[0]));
            assert!((h_cpu[0].hyperscore - h_ref[0].hyperscore).abs() < 1e-6);
            assert_eq!(h_cpu[0].class, h_ref[0].class);
            // the self pair is two copies of one peptide (its own FDR group)
            let overlap = if x.sequence == y.sequence { Overlap::Identical } else { Overlap::Distinct };
            assert_eq!((h_cpu[0].overlap, h_ref[0].overlap), (overlap, overlap), "{sx},{sy}");
        }
    }

    #[test]
    fn reflect_finds_loop_link_and_rejects_linear() {
        let l = peptide("AEFGHDSTWKLMNPQSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let kernel = kernel_for(&db, &cfg);
        let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(Some(&kernel));

        let ions = chain_ions(&l, &db.modifications, &[Kind::B, Kind::Y], Link::Loop { first: 9, second: 18, shift: DSS });
        let hits = xl.score(&spectrum(l.monoisotopic + DSS, 3, &ions));
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].kind, LinkKind::Loop);
        assert_eq!((hits[0].alpha_site, hits[0].beta_site), (9, 18));

        let linear = IonSeries::new(&l, Kind::B, &db.modifications)
            .chain(IonSeries::new(&l, Kind::Y, &db.modifications))
            .map(|i| (i.kind, i.monoisotopic_mass))
            .collect::<Vec<_>>();
        assert!(xl.score(&spectrum(l.monoisotopic, 2, &linear)).is_empty());
    }

    #[test]
    fn chain_filter_keeps_the_true_chains() {
        use crate::crosslink_kernel::{ChainKernel, KernelParams};
        let (db, a, b) = pair_fixture();
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let kernel = kernel_for(&db, &cfg);
        let q = pair_spectrum(&db, &a, &b, 3, 9);
        let m = a.monoisotopic + b.monoisotopic + DSS;
        let params = KernelParams {
            precursor_mass: m,
            max_fragment_charge: 3,
            fragment_tol: sc.fragment_tol.into(),
            slack: 0.05,
            min_matched: 3,
            max_survivors: 40,
        };
        let survivors = kernel.survivors(&q, &params);
        assert!(survivors.windows(2).all(|w| w[0].peptide < w[1].peptide));
        let find = |p: &Peptide| {
            survivors
                .iter()
                .find(|s| db[PeptideIx(s.peptide)].sequence == p.sequence && !db[PeptideIx(s.peptide)].decoy)
                .unwrap_or_else(|| panic!("{:?} missing", String::from_utf8_lossy(&p.sequence)))
        };
        assert_eq!(find(&a).site, 3);
        assert_eq!(find(&b).site, 9);
        // the top-K limit is honoured, and the true chains rank inside it
        assert!(survivors.len() <= 40, "{} survivors", survivors.len());
    }

    #[test]
    fn linear_tolerance_matches_sage_bounds() {
        use crate::crosslink_kernel::LinearTol;
        for tol in [Tolerance::Ppm(-10.0, 12.0), Tolerance::Da(-0.02, 0.03), Tolerance::Pct(-0.001, 0.002)] {
            let lin: LinearTol = tol.into();
            for c in [150.0f32, 987.654, 2500.0] {
                let (a, b) = (tol.bounds(c), lin.bounds(c));
                assert!((a.0 - b.0).abs() < 1e-3 && (a.1 - b.1).abs() < 1e-3, "{tol:?} {c}");
            }
        }
    }

    #[test]
    fn backend_selection_rules() {
        let (db, _, _) = pair_fixture();
        let cfg = |json: &str| serde_json::from_str::<CrosslinkSettings>(json).unwrap();
        assert!(make_kernel(&cfg("{}"), &db).unwrap().is_none());
        assert!(make_kernel(&cfg(r#"{"backend":"reflect"}"#), &db).unwrap().is_some());
        // cleavable reagents ignore the backend
        assert!(make_kernel(&cfg(r#"{"reagent":"dsso","backend":"reflect"}"#), &db).unwrap().is_none());
        // `auto` never fails; explicit `gpu` fails when no GPU backend is available
        assert!(make_kernel(&cfg(r#"{"backend":"auto"}"#), &db).is_ok());
        #[cfg(not(feature = "gpu"))]
        assert!(make_kernel(&cfg(r#"{"backend":"gpu"}"#), &db).err().unwrap().contains("--features gpu"));
        assert!(serde_json::from_str::<CrosslinkSettings>(r#"{"backend":"cuda"}"#).is_err());
        // `auto` leaves large databases to the cpu backend
        assert!(auto_takes_gpu(db.peptides.len()) && auto_takes_gpu(AUTO_GPU_MAX_PEPTIDES));
        assert!(!auto_takes_gpu(AUTO_GPU_MAX_PEPTIDES + 1) && !auto_takes_gpu(7_295_838));
    }

    /// One GPU test at a time. Windows' software renderer (WARP) and a
    /// hardware GPU busy at once in one process crashed the test process now
    /// and then (6 of 40 runs, a segmentation fault in the drivers); either on
    /// its own never did (0 of 40 each, four tests at once). A search opens
    /// one GPU, so only the tests, which open every adapter, take turns.
    fn gpu_turn() -> std::sync::MutexGuard<'static, ()> {
        static TURN: std::sync::Mutex<()> = std::sync::Mutex::new(());
        TURN.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// The GPU kernel on every adapter of this machine (hardware and software,
    /// each driver API), or none when there is no GPU support.
    /// `XNOVA_TEST_GPU=<part of a name>` keeps the adapters so named
    #[cfg(feature = "gpu")]
    fn gpu_kernels(db: &IndexedDatabase, cfg: &CrosslinkSettings) -> Vec<crate::crosslink_gpu::GpuKernel> {
        use crate::crosslink_kernel::{ChainKernel, IonTable};
        let only = std::env::var("XNOVA_TEST_GPU").ok().map(|s| s.to_lowercase());
        crate::crosslink_gpu::GpuKernel::on_every_adapter(|| IonTable::build(db, |p| cfg.link_sites(p)))
            .into_iter()
            .filter(|k| match (k, &only) {
                (Ok(k), Some(only)) => k.adapter_name().to_lowercase().contains(only),
                _ => true,
            })
            .filter_map(|k| match k {
                Ok(k) => {
                    eprintln!("GPU kernel on: {}", k.name());
                    Some(k)
                }
                Err(e) => {
                    eprintln!("adapter skipped: {e}");
                    None
                }
            })
            .collect()
    }

    /// Survivors of `gpu` must equal the CPU reference exactly (score to float accuracy)
    #[cfg(feature = "gpu")]
    fn assert_same_survivors(
        want: &[crate::crosslink_kernel::Survivor],
        got: &[crate::crosslink_kernel::Survivor],
        what: &str,
    ) {
        assert_eq!(
            want.iter().map(|s| s.peptide).collect::<Vec<_>>(),
            got.iter().map(|s| s.peptide).collect::<Vec<_>>(),
            "survivor sets differ ({what})"
        );
        for (w, g) in want.iter().zip(got) {
            assert_eq!((w.site, w.matched), (g.site, g.matched), "peptide {} ({what})", w.peptide);
            assert!((w.score - g.score).abs() < 1e-3, "peptide {}: {} vs {} ({what})", w.peptide, w.score, g.score);
        }
    }

    #[cfg(feature = "gpu")]
    #[test]
    fn gpu_kernel_matches_cpu_reference() {
        use crate::crosslink_kernel::{ChainKernel, KernelParams};
        let _gpu = gpu_turn();
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let c = peptide("AKCDKEFRQLMNR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        for p in [&a, &b, &c] {
            targets.push(p.clone());
        }
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let cpu = kernel_for(&db, &cfg);
        let gpus = gpu_kernels(&db, &cfg);
        if gpus.is_empty() {
            eprintln!("skipping GPU parity test: no adapter");
            return;
        }

        for gpu in &gpus {
            let mut compared = 0usize;
            for (x, y, sx, sy) in [(&a, &b, 3, 9), (&b, &c, 9, 1), (&a, &c, 3, 4), (&c, &c, 1, 4)] {
                let q = pair_spectrum(&db, x, y, sx, sy);
                for (max_charge, slack, min_matched) in [(2u8, 0.0f32, 1u16), (3, 0.05, 3), (4, 0.03, 2)] {
                    let params = KernelParams {
                        precursor_mass: x.monoisotopic + y.monoisotopic + DSS,
                        max_fragment_charge: max_charge,
                        fragment_tol: sc.fragment_tol.into(),
                        slack,
                        min_matched,
                        max_survivors: usize::MAX,
                    };
                    let want = cpu.survivors(&q, &params);
                    let what = format!("{}, charge<{max_charge}, slack {slack}, min {min_matched}", gpu.name());
                    assert_same_survivors(&want, &gpu.survivors(&q, &params), &what);
                    compared += want.len();
                }
            }
            assert!(compared > 100, "parity test compared too little: {compared}");
            eprintln!("{}: GPU and CPU agree on {compared} survivors", gpu.name());
        }
    }

    /// Peaks exactly on a tolerance window's edges count on every device:
    /// rounding differences (GPU division, fused multiply-add) once dropped them
    #[cfg(feature = "gpu")]
    #[test]
    fn gpu_kernel_agrees_on_window_edges() {
        use crate::crosslink_kernel::{ChainKernel, IonTable, KernelParams};
        let _gpu = gpu_turn();
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(200);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let cfg = CrosslinkSettings::default();
        let cpu = kernel_for(&db, &cfg);
        let gpus = gpu_kernels(&db, &cfg);
        if gpus.is_empty() {
            eprintln!("skipping GPU window-edge test: no adapter");
            return;
        }
        let table = IonTable::build(&db, |p| cfg.link_sites(p));
        let ia = db.peptides.iter().position(|p| p.sequence == a.sequence).unwrap();

        for tol in [Tolerance::Ppm(-10.0, 10.0), Tolerance::Ppm(-7.0, 13.0), Tolerance::Da(-0.02, 0.02)] {
            for slack in [0.0f32, 0.03] {
                let params = KernelParams {
                    precursor_mass: a.monoisotopic + b.monoisotopic + DSS,
                    max_fragment_charge: 4,
                    fragment_tol: tol.into(),
                    slack,
                    min_matched: 1,
                    max_survivors: usize::MAX,
                };
                // a peak on each edge of every window of peptide `a`
                let shift = params.precursor_mass - table.peptide_mass[ia];
                let mut masses = Vec::new();
                for &mass in &table.ion_mass[table.ion_off[ia] as usize..table.ion_off[ia + 1] as usize] {
                    for (inv_z, slack_z) in params.charge_terms() {
                        let (lo, hi) = params.fragment_tol.bounds(mass * inv_z);
                        let (slo, shi) = params.fragment_tol.bounds((mass + shift) * inv_z);
                        masses.extend([lo, hi, slo - slack_z, shi + slack_z]);
                    }
                }
                masses.sort_by(f32::total_cmp);
                masses.dedup();
                let q = ProcessedSpectrum {
                    level: 2,
                    id: "edges".into(),
                    intensities: (0..masses.len()).map(|i| 50.0 + (i % 11) as f32).collect(),
                    charges: vec![1; masses.len()],
                    masses,
                    ..Default::default()
                };

                let want = cpu.survivors(&q, &params);
                let on_a = want.iter().find(|s| s.peptide as usize == ia).expect("peptide a survives");
                assert!(on_a.matched >= 20, "edge peaks should count: {on_a:?}");
                for gpu in &gpus {
                    assert_same_survivors(&want, &gpu.survivors(&q, &params), &format!("{}, {tol:?}, slack {slack}", gpu.name()));
                }
            }
        }
    }

    /// Peaks on the GPU's peak-table bin edges (every half dalton) and one
    /// float step to either side count exactly as the CPU's binary search
    /// counts them: the table only says where to start looking
    #[cfg(feature = "gpu")]
    #[test]
    fn gpu_kernel_agrees_on_peak_table_edges() {
        use crate::crosslink_kernel::{ChainKernel, KernelParams};
        let _gpu = gpu_turn();
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(200);
        targets.push(a.clone());
        targets.push(b.clone());
        let db = database(targets);
        let cfg = CrosslinkSettings::default();
        let cpu = kernel_for(&db, &cfg);
        let gpus = gpu_kernels(&db, &cfg);
        if gpus.is_empty() {
            eprintln!("skipping GPU peak-table test: no adapter");
            return;
        }
        let mut masses = Vec::new();
        for k in 200..5000u32 {
            let edge = k as f32 / 2.0;
            masses.extend([f32::from_bits(edge.to_bits() - 1), edge, f32::from_bits(edge.to_bits() + 1)]);
        }
        let q = ProcessedSpectrum {
            level: 2,
            id: "bin edges".into(),
            intensities: (0..masses.len()).map(|i| 10.0 + (i % 13) as f32).collect(),
            charges: vec![1; masses.len()],
            masses,
            ..Default::default()
        };
        for tol in [Tolerance::Ppm(-10.0, 10.0), Tolerance::Da(-0.5, 0.5), Tolerance::Da(0.0, 0.0)] {
            let params = KernelParams {
                precursor_mass: a.monoisotopic + b.monoisotopic + DSS,
                max_fragment_charge: 3,
                fragment_tol: tol.into(),
                slack: 0.0,
                min_matched: 1,
                max_survivors: usize::MAX,
            };
            let want = cpu.survivors(&q, &params);
            // (a zero-width window catches only peaks equal to an ion)
            assert!(!want.is_empty(), "{tol:?}: no survivors");
            for gpu in &gpus {
                assert_same_survivors(&want, &gpu.survivors(&q, &params), &format!("{}, {tol:?}", gpu.name()));
            }
        }
    }

    /// A batch of many queries gives each query the survivors it gets on its
    /// own, through every path a large search takes: several batches, the
    /// copy-back buffer growing, a batch halved, a lone query read whole. The
    /// best-`max_survivors` cut is the one `top_survivors` makes of every
    /// score, as when the GPU copied every score back.
    #[cfg(feature = "gpu")]
    #[test]
    fn gpu_batches_keep_every_survivor() {
        use crate::crosslink_kernel::{top_survivors, ChainKernel, KernelParams, Survivor};
        let _gpu = gpu_turn();
        let a = peptide("GLEKVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWKLIR", "PROT_B", Position::Internal);
        let c = peptide("AKCDKEFRQLMNR", "PROT_C", Position::Internal);
        let mut targets = distractors(400);
        for p in [&a, &b, &c] {
            targets.push(p.clone());
        }
        let db = database(targets);
        let sc = scorer(&db);
        let cfg = CrosslinkSettings::default();
        let cpu = kernel_for(&db, &cfg);
        let pairs = [(&a, &b, 3, 9), (&b, &c, 9, 1), (&a, &c, 3, 4), (&c, &c, 1, 4)];
        let spectra: Vec<ProcessedSpectrum> = pairs.iter().map(|&(x, y, sx, sy)| pair_spectrum(&db, x, y, sx, sy)).collect();
        // several hypotheses per spectrum, one after another as a search sends them
        let mut queries = Vec::new();
        for (q, &(x, y, _, _)) in spectra.iter().zip(&pairs) {
            for (max_charge, slack, min_matched, max_survivors) in
                [(2u8, 0.0f32, 1u16, usize::MAX), (3, 0.05, 3, 7), (4, 0.03, 2, 40), (3, 0.01, 1, 1)]
            {
                let params = KernelParams {
                    precursor_mass: x.monoisotopic + y.monoisotopic + DSS,
                    max_fragment_charge: max_charge,
                    fragment_tol: sc.fragment_tol.into(),
                    slack,
                    min_matched,
                    max_survivors,
                };
                queries.push((q, params));
            }
        }
        let mut gpus = gpu_kernels(&db, &cfg);
        if gpus.is_empty() {
            eprintln!("skipping GPU batch test: no adapter");
            return;
        }
        for gpu in &mut gpus {
            let name = gpu.name().to_string();
            // each query on its own with every survivor (the CPU's too), then the cut
            let want: Vec<Vec<Survivor>> = queries
                .iter()
                .map(|(q, p)| {
                    let every = KernelParams { max_survivors: usize::MAX, ..*p };
                    let all = gpu.survivors(q, &every);
                    assert_same_survivors(&cpu.survivors(q, &every), &all, &name);
                    top_survivors(all, p.max_survivors)
                })
                .collect();
            assert!(want.iter().any(|w| w.len() == 7) && want.iter().any(|w| w.len() == 1), "the cuts should bite");
            assert!(want.iter().any(|w| w.len() > 100), "some queries should keep many survivors");
            let check = |gpu: &crate::crosslink_gpu::GpuKernel, what: &str| {
                let got = gpu.survivors_many(&queries);
                assert_eq!(got.len(), want.len(), "{name}, {what}");
                for (i, (w, g)) in want.iter().zip(&got).enumerate() {
                    assert_eq!(w, g, "query {i} ({name}, {what})");
                }
            };
            check(gpu, "one batch");
            gpu.squeeze(16, 2, 30);
            check(gpu, "batches halved, lone queries read whole");
            gpu.squeeze(3, 2, usize::MAX);
            check(gpu, "batches of 3, a growing copy-back buffer");
            eprintln!("{name}: batches agree on {} queries", queries.len());
        }
    }

    /// `score_many` finds in each spectrum what `score` finds: with the CPU
    /// kernel, and with the GPU's batches
    #[test]
    fn score_many_finds_what_score_finds() {
        use crate::crosslink_kernel::ChainKernel;
        let _gpu = gpu_turn();
        use std::sync::atomic::{AtomicUsize, Ordering};
        let (db, a, b) = pair_fixture();
        let sc = Scorer { report_psms: 3, min_isotope_err: -1, max_isotope_err: 1, ..scorer(&db) };
        let cfg = CrosslinkSettings::default();
        let mut spectra = vec![pair_spectrum(&db, &a, &b, 3, 9), pair_spectrum(&db, &b, &a, 9, 3)];
        // a spectrum of unknown charge (every charge tried), one without a precursor
        let mut unknown = pair_spectrum(&db, &a, &b, 3, 9);
        unknown.precursors[0].charge = None;
        spectra.push(unknown);
        let mut none = pair_spectrum(&db, &a, &b, 3, 9);
        none.precursors.clear();
        spectra.push(none);
        let refs: Vec<&ProcessedSpectrum> = spectra.iter().collect();

        let mut kernels: Vec<Box<dyn ChainKernel>> = vec![Box::new(kernel_for(&db, &cfg))];
        #[cfg(feature = "gpu")]
        kernels.extend(gpu_kernels(&db, &cfg).into_iter().map(|k| Box::new(k) as Box<dyn ChainKernel>));
        for kernel in &kernels {
            let xl = CrosslinkScorer::new(&sc, &cfg).with_kernel(Some(kernel.as_ref()));
            let done = AtomicUsize::new(0);
            let many = xl.score_many(&refs, &|_| {
                done.fetch_add(1, Ordering::Relaxed);
            });
            assert_eq!(done.load(Ordering::Relaxed), spectra.len(), "{}", kernel.name());
            let key = |m: &CrosslinkMatch| {
                (m.alpha, m.beta, m.alpha_site, m.beta_site, m.charge, m.hyperscore.to_bits(), m.rank, m.ims.to_bits())
            };
            for (i, (q, found)) in spectra.iter().zip(&many).enumerate() {
                let one = xl.score(q);
                assert_eq!(
                    one.iter().map(key).collect::<Vec<_>>(),
                    found.iter().map(key).collect::<Vec<_>>(),
                    "spectrum {i} ({})",
                    kernel.name()
                );
            }
            assert!(!many[0].is_empty() && !many[2].is_empty() && many[3].is_empty(), "{}", kernel.name());
        }
    }

    fn csm(score: f64, class: PairClass, kind: LinkKind, alpha: u32, beta: Option<u32>) -> CrosslinkMatch {
        CrosslinkMatch {
            hyperscore: score,
            class,
            kind,
            intra_protein: true,
            alpha: PeptideIx(alpha),
            beta: beta.map(PeptideIx),
            ..Default::default()
        }
    }

    #[test]
    fn q_values_count_each_target_decoy_pair() {
        use PairClass::*;
        // sorted best-first: 8 TT, then TD, DD, TT ...
        let classes = [TT, TT, TT, TT, TT, TT, TT, TT, TD, DD, TT, TD, TD];
        let q = q_from_sorted(&classes, false);
        // After 8 TT: fdr 0. After TD: 1/8. After DD: still 1 false of 8 (a
        // decoy-decoy pair takes nothing off). After the next TT: 1/9
        assert_eq!(q[7], 0.0);
        assert!((q[8] - 1.0 / 9.0).abs() < 1e-6, "the best FDR at or beyond the rank");
        assert!((q[10] - 1.0 / 9.0).abs() < 1e-6);
        // After the next two TD: td=3, tt=9 -> 3/9
        assert!((q[12] - 3.0 / 9.0).abs() < 1e-6);
        // never fewer than the decoy-decoy pairs
        let q = q_from_sorted(&[TT, TT, TT, TT, DD, DD, TD], false);
        assert!((q[5] - 2.0 / 4.0).abs() < 1e-6);
        assert!((q[6] - 2.0 / 4.0).abs() < 1e-6);
        // monotone non-decreasing along the list
        assert!(q.windows(2).all(|w| w[0] <= w[1]));
    }

    /// Matches at 1% CSM FDR whose crosslinks are not at 1%: ten crosslinks
    /// of ten matches each, then a target-decoy and three target crosslinks
    /// of one match each. As matches the three are at 1/103 FDR; as
    /// crosslinks, 1 false of 13. Only both q-values together leave them out.
    #[test]
    fn accepted_matches_need_their_crosslink_within_the_level_too() {
        use PairClass::*;
        let pair = |score: f64, class, alpha| CrosslinkMatch { alpha_score: score, beta_score: score, ..csm(score, class, LinkKind::Inter, alpha, Some(alpha + 100)) };
        let mut m = Vec::new();
        for link in 0..10 {
            for k in 0..10 {
                m.push(pair(60.0 + link as f64 + k as f64 * 0.01, TT, link));
            }
        }
        m.push(pair(51.0, TD, 50));
        for (i, score) in [50.0, 49.0, 48.0].into_iter().enumerate() {
            m.push(pair(score, TT, 60 + i as u32));
        }
        let (csms, links) = assign_q_values(&mut m);
        assert_eq!((csms, links), (103, 10));
        let singles = &m[101..];
        assert!(singles.iter().all(|x| x.spectrum_q <= 0.01), "at 1% as matches: {:?}", singles.iter().map(|x| x.spectrum_q).collect::<Vec<_>>());
        assert!(singles.iter().all(|x| x.crosslink_q > 0.07), "not as crosslinks: {:?}", singles.iter().map(|x| x.crosslink_q).collect::<Vec<_>>());
        assert!(singles.iter().all(|x| !x.accepted(0.01) && x.accepted(0.1)));
        assert_eq!(m.iter().filter(|x| x.accepted(0.01)).count(), 100, "the ten crosslinks' matches");
        // decoys never
        let mut decoy = m[0].clone();
        decoy.class = TD;
        assert!(!decoy.accepted(1.0));
    }

    /// A pair with one strong and one barely matched peptide ranks below a
    /// pair of two fair peptides, whatever their joint scores
    #[test]
    fn pairs_rank_by_their_weaker_peptide() {
        use PairClass::*;
        let pair = |joint: f64, a: f64, b: f64, class, alpha| CrosslinkMatch { alpha_score: a, beta_score: b, ..csm(joint, class, LinkKind::Inter, alpha, Some(alpha + 100)) };
        let mut m = Vec::new();
        // ten true pairs of two fair peptides, joint scores around 60
        for i in 0..10 {
            m.push(pair(60.0 + i as f64, 30.0, 28.0 + i as f64 * 0.1, TT, i));
        }
        // lopsided chance pairs with higher joint scores: one target, two decoys
        m.push(pair(90.0, 80.0, 8.0, TD, 50));
        m.push(pair(88.0, 78.0, 9.0, TD, 51));
        m.push(pair(86.0, 76.0, 7.0, TT, 52));
        assert_eq!(rank_score(&m[0]), 28.0);
        assert_eq!(rank_score(&m[10]), 8.0);
        let (csms, _) = assign_q_values(&mut m);
        assert_eq!(csms, 10, "the fair pairs pass, the lopsided target does not");
        assert!(m[..10].iter().all(|x| x.spectrum_q == 0.0));
        assert!(m[12].spectrum_q > 0.01);
        // loop-links keep their hyperscore
        assert_eq!(rank_score(&csm(40.0, TT, LinkKind::Loop, 1, None)), 40.0);
    }

    /// Matches of precursors whose charge was guessed do not set the
    /// threshold for the others
    #[test]
    fn guessed_charges_have_their_own_fdr() {
        use PairClass::*;
        let pair = |score: f64, class, alpha, guessed| CrosslinkMatch { alpha_score: score, beta_score: score, charge_guessed: guessed, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 100)) };
        let mut m = Vec::new();
        for i in 0..20 {
            m.push(pair(30.0 + i as f64, TT, i, false));
        }
        // guessed charges: chance matches with the highest scores of all
        for i in 0..6 {
            m.push(pair(100.0 + i as f64, if i % 3 == 0 { TT } else { TD }, 40 + i, true));
        }
        let (csms, _) = assign_q_values(&mut m);
        assert_eq!(csms, 20);
        assert!(m[..20].iter().all(|x| x.spectrum_q == 0.0), "untouched by the guessed-charge decoys above them");
        assert!(m[20..].iter().all(|x| x.spectrum_q > 0.5));
    }

    /// A crosslink matched at a recorded and at a guessed charge passes in
    /// both groups, and is still one crosslink
    #[test]
    fn crosslinks_in_two_groups_count_once() {
        use PairClass::*;
        let pair = |score: f64, alpha, guessed| CrosslinkMatch { alpha_score: score, beta_score: score, charge_guessed: guessed, ..csm(2.0 * score, TT, LinkKind::Inter, alpha, Some(alpha + 100)) };
        let mut m: Vec<CrosslinkMatch> = (0..5).map(|i| pair(40.0 + i as f64, i, false)).collect();
        // links 0 and 1 again, at guessed charges; link 7 only there
        m.push(pair(45.0, 0, true));
        m.push(pair(44.0, 1, true));
        m.push(pair(43.0, 7, true));
        let (csms, links) = assign_q_values(&mut m);
        assert!(m.iter().all(|x| x.spectrum_q == 0.0 && x.crosslink_q == 0.0));
        assert_eq!(csms, 8);
        assert_eq!(links, 6, "links 0-4 and 7, each once (it was 8)");
    }

    /// The precursor mass error of each run is learned from a first pass, and
    /// matches outside it are left out
    #[test]
    fn precursor_window_is_learned_per_run() {
        use PairClass::*;
        let pair = |score: f64, class, alpha, file, ppm: f32| CrosslinkMatch { alpha_score: score, beta_score: score, file_id: file, precursor_ppm: ppm, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 1000)) };
        let mut m = Vec::new();
        // run 0: 60 confident pairs around +6 ppm; run 1: 60 around -2 ppm
        for i in 0..60u32 {
            m.push(pair(50.0 + i as f64, TT, i, 0, 6.0 + (i % 7) as f32 - 3.0));
            m.push(pair(50.0 + i as f64, TT, 200 + i, 1, -2.0 + (i % 5) as f32 - 2.0));
        }
        // weaker matches: a target of run 0 at -12 ppm (outside), one at +7 (inside), and decoys between
        m.push(pair(20.0, TT, 500, 0, -12.0));
        m.push(pair(19.0, TT, 501, 0, 7.0));
        m.push(pair(21.0, TD, 502, 0, -9.0));
        m.push(pair(20.5, TD, 503, 0, -14.0));
        assert_eq!(assign_q_values(&mut m).0, 120, "one pass: the decoys keep both weak targets out");
        let windows = precursor_windows(&m);
        let (lo, hi) = windows[&0];
        assert!(lo > -4.0 && lo < 2.0 && hi > 10.0 && hi < 16.0, "{lo} {hi}");
        let (lo, hi) = windows[&1];
        assert!(lo < -4.0 && hi < 4.0, "{lo} {hi}");
        let (counts, windows) = assign_q_values_in_window(&mut m);
        assert_eq!(windows.len(), 2);
        assert_eq!(counts.csms, 121, "the weak target inside the window passes: the decoys were outside");
        assert_eq!(m[120].spectrum_q, 1.0, "outside the window");
        assert_eq!(m[120].crosslink_q, 1.0);
        assert_eq!(m[121].spectrum_q, 0.0);
        // too few confident matches: one pass, no window
        let mut few: Vec<CrosslinkMatch> = (0..10).map(|i| pair(50.0, TT, i, 0, 6.0)).collect();
        let (counts, windows) = assign_q_values_in_window(&mut few);
        assert!(windows.is_empty());
        assert_eq!(counts.csms, 10);
    }

    #[test]
    fn q_values_loops_use_decoys_plus_one_over_targets() {
        use PairClass::*;
        let q = q_from_sorted(&[TT, TT, TT, TT, DD, TT], true);
        // (decoys + 1) / targets: 1/4 after four targets, 2/4 after the decoy
        // and 2/5 after the next target; a q-value is the minimum FDR at or
        // beyond a rank, so the decoy and the target after it become 0.4
        assert!((q[3] - 0.25).abs() < 1e-6);
        assert!((q[4] - 0.4).abs() < 1e-6);
        assert!((q[5] - 0.4).abs() < 1e-6);
        // ten targets above every decoy are not at 1% (they were at 0)
        let q = q_from_sorted(&[[TT; 10].as_slice(), &[DD]].concat(), true);
        assert!((q[9] - 0.1).abs() < 1e-6);
        // a hundred are
        let q = q_from_sorted(&[TT; 100], true);
        assert!((q[99] - 0.01).abs() < 1e-6);
        // pairs keep max(TD, DD) / TT
        assert_eq!(q_from_sorted(&[TT; 10], false)[9], 0.0);
    }

    /// The loop-link group of the libraries: a few false loop-links above all
    /// decoys pass no longer, while the pairs' group is unchanged
    #[test]
    fn small_loop_groups_pass_nothing_by_luck() {
        use PairClass::*;
        let pair = |score: f64, class, alpha| CrosslinkMatch { alpha_score: score, beta_score: score, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 1000)) };
        let mut m: Vec<CrosslinkMatch> = (0..200).map(|i| pair(40.0 + i as f64 * 0.1, TT, i)).collect();
        m.push(pair(30.0, TD, 300));
        // ten target loop-links above the first decoy loop-link
        for i in 0..10 {
            m.push(csm(70.0 - i as f64, TT, LinkKind::Loop, 400 + i, None));
        }
        m.push(csm(50.0, DD, LinkKind::Loop, 420, None));
        let (csms, links) = assign_q_values(&mut m);
        assert_eq!((csms, links), (200, 200), "the pairs only");
        assert!(m[..200].iter().all(|x| x.spectrum_q == 0.0));
        assert!(m[201..211].iter().all(|x| x.spectrum_q >= 0.1 && x.crosslink_q >= 0.1));
    }

    #[test]
    fn overlap_of_two_sequences() {
        use Overlap::*;
        assert_eq!(Overlap::of(b"PEPTIDEK", b"PEPTIDEK"), Identical);
        assert_eq!(Overlap::of(b"PEPTIDEK", b"PEPTLDEK"), Identical, "I and L alike");
        assert_eq!(Overlap::of(b"VSTAAMQR", b"GLEKVSTAAMQR"), Nested, "a missed cleavage apart");
        assert_eq!(Overlap::of(b"GLEKVSTAAMQR", b"EKVSTA"), Nested);
        assert_eq!(Overlap::of(b"GLEKVSTAAMQR", b"TDYHFPNEWKLIR"), Distinct);
        assert_eq!(Overlap::of(b"PEPTIDEK", b"PEPTIDER"), Distinct);
    }

    /// Pairs of one peptide twice get their FDR among themselves: their
    /// decoys no longer hold back the other intra-protein pairs, and their
    /// crosslinks need two CSMs
    #[test]
    fn identical_pairs_have_their_own_fdr() {
        use PairClass::*;
        let pair = |score: f64, class, alpha, beta| CrosslinkMatch { alpha_score: score, beta_score: score, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(beta)) };
        // 200 intra-protein pairs of two peptides, all targets
        let mut m: Vec<CrosslinkMatch> = (0..200).map(|i| pair(40.0 + i as f64 * 0.1, TT, i, i + 1000)).collect();
        m.push(pair(30.0, TD, 300, 1300));
        // 26 pairs of one peptide twice, above most of them; 6 are decoys
        for i in 0..26 {
            let class = if i % 4 == 3 { DD } else { TT };
            m.push(CrosslinkMatch { overlap: Overlap::Identical, ..pair(75.0 - i as f64, class, 500 + i, 500 + i) });
        }
        let (csms, links) = assign_q_values(&mut m);
        assert_eq!((csms, links), (203, 200), "three matches of one peptide twice, none of their crosslinks");
        assert!(m[..200].iter().all(|x| x.spectrum_q == 0.0), "untouched by the identical pairs' decoys");
        // the pairs' estimate, max(TD, DD) / TT: 6 / 20 after all of them
        let identical = &m[201..];
        assert!(identical[..3].iter().all(|x| x.spectrum_q == 0.0));
        assert!((identical[25].spectrum_q - 6.0 / 20.0).abs() < 1e-6, "{}", identical[25].spectrum_q);
        // one CSM each: none of their crosslinks passes, at any level
        assert!(identical.iter().all(|x| x.crosslink_q == 1.0 && !x.accepted(0.5)));

        // a second CSM of each: the crosslinks above every decoy pass
        let mut two = m.clone();
        for i in 0..26 {
            let mut again = two[201 + i].clone();
            again.alpha_score -= 0.5;
            again.beta_score -= 0.5;
            again.hyperscore -= 1.0;
            two.push(again);
        }
        assign_q_values(&mut two);
        let passed: Vec<u32> = two.iter().filter(|x| x.overlap == Overlap::Identical && x.accepted(0.01)).map(|x| x.alpha.0).collect();
        assert_eq!(passed.len(), 6, "both CSMs of the three crosslinks above every decoy: {passed:?}");
        assert!(passed.iter().all(|&a| a < 503));

        // pooled with the other intra-protein pairs, their decoys held all those back
        for x in &mut m {
            x.overlap = Overlap::Distinct;
        }
        assert_eq!(assign_q_values(&mut m).0, 3, "only the identical targets above every decoy");
    }

    /// A crosslink's CSMs count in its rank: below two decoys by its best CSM,
    /// a target crosslink with three CSMs passes, one with a single CSM does
    /// not. The CSM level is unchanged. A decoy crosslink with three weak
    /// CSMs would gain as much: then only CSMs at 1% CSM FDR count.
    #[test]
    fn crosslinks_with_more_csms_rank_higher() {
        use PairClass::*;
        let pair = |score: f64, class, alpha| CrosslinkMatch { alpha_score: score, beta_score: score, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 1000)) };
        let mut base: Vec<CrosslinkMatch> = (0..50).map(|i| pair(60.0 + i as f64 * 0.1, TT, i)).collect();
        base.push(pair(56.0, TD, 200));
        base.push(pair(55.0, TD, 201));
        // one CSM: below both decoys, 2 / 51
        let mut one = base.clone();
        one.push(pair(54.0, TT, 300));
        assign_q_values(&mut one);
        assert!((one[52].crosslink_q - 2.0 / 51.0).abs() < 1e-6, "{}", one[52].crosslink_q);
        // three CSMs: 54 + 6 ln 3 = 60.6, above both decoys
        let mut three = base.clone();
        for k in 0..3 {
            three.push(pair(54.0 - k as f64 * 0.1, TT, 300));
        }
        let counts = crosslink_fdr(&mut three);
        assert_eq!((counts.unique, counts.support, counts.unique_other), (51, CsmSupport::All, 50));
        assert!(three[52..].iter().all(|x| x.crosslink_q == 0.0));
        assert!(three[52..].iter().all(|x| x.spectrum_q > 0.01), "each CSM still below both decoys");
        // a decoy would gain as targets do: 58 + 6 ln 3 = 64.6, above 46 of the
        // targets. Its CSMs are not at 1% CSM FDR: counting only those keeps
        // all 50 targets, so that count stays
        let mut decoy = base.clone();
        for k in 0..3 {
            decoy.push(pair(58.0 - k as f64 * 0.1, TD, 400));
        }
        let counts = crosslink_fdr(&mut decoy);
        assert_eq!((counts.unique, counts.support, counts.unique_other), (50, CsmSupport::Confident, 4));
        assert!(decoy[..50].iter().all(|x| x.crosslink_q == 0.0));
        assert!(decoy[52..].iter().all(|x| x.spectrum_q > 0.01 && x.crosslink_q > 0.01));
    }

    /// Many runs of one sample (the shape of RNA Pol II's 21 timsTOF runs):
    /// decoy crosslinks of a species seen again and again gather weak CSMs.
    /// Counting them all, those decoys rank among the targets; counting only
    /// CSMs at 1% CSM FDR keeps them below and passes 25% more, so that count
    /// stays. Targets whose extra CSMs are at 1% gain either way. With less
    /// than 10% more (a near tie), all CSMs keep counting.
    #[test]
    fn weak_csms_count_only_where_they_help() {
        use PairClass::*;
        let pair = |score: f64, class, alpha| CrosslinkMatch { alpha_score: score, beta_score: score, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 1000)) };
        // 300 target crosslinks, one CSM each, and two with three strong CSMs
        let mut m: Vec<CrosslinkMatch> = (0..300).map(|i| pair(40.0 + i as f64 * 0.1, TT, i)).collect();
        for k in 0..3 {
            m.push(pair(60.0 - k as f64 * 0.1, TT, 500));
            m.push(pair(55.0 - k as f64 * 0.1, TT, 501));
        }
        // weak decoys: four crosslinks of 20 CSMs each, below every target CSM
        for d in 0..4 {
            for k in 0..20 {
                m.push(pair(30.0 - d as f64 - k as f64 * 0.01, TD, 600 + d));
            }
        }
        let counts = crosslink_fdr(&mut m);
        assert_eq!(counts.support, CsmSupport::Confident);
        assert_eq!(counts.unique, 302, "every target crosslink");
        assert_eq!(counts.unique_other, 242, "all CSMs counted: 30 + 6 ln 20 = 48.0 lifts the decoys above 80 targets");
        assert!(m[..306].iter().all(|x| x.spectrum_q == 0.0 && x.crosslink_q == 0.0));
        assert!(m[306..].iter().all(|x| x.crosslink_q > 0.0), "the decoys rank below every target");
        // the counts agree with assign_q_values
        assert_eq!(assign_q_values(&mut m), (counts.csms, counts.unique));

        // a near tie: three decoys of three weak CSMs among 200 targets hold
        // back 15 of them counting all CSMs; counting those at 1% passes all
        // 200, but that is only 8% more
        let mut near: Vec<CrosslinkMatch> = (0..200).map(|i| pair(40.0 + i as f64 * 0.1, TT, i)).collect();
        for d in 0..3 {
            for k in 0..3 {
                near.push(pair(35.0 - d as f64 * 0.1 - k as f64 * 0.01, TD, 700 + d));
            }
        }
        let counts = crosslink_fdr(&mut near);
        assert_eq!((counts.support, counts.unique, counts.unique_other), (CsmSupport::All, 185, 200));
    }

    /// What the partner's evidence adds to a pair's rank score: its margin up
    /// to 20 (20 with no other partner) and 3 per stub peak of the partner
    #[test]
    fn partner_terms_of_a_pair() {
        use PairClass::*;
        let pair = CrosslinkMatch {
            alpha_score: 40.0,
            beta_score: 30.0,
            partners: 3,
            partner_margin: 7.5,
            ..csm(70.0, TT, LinkKind::Inter, 1, Some(2))
        };
        assert_eq!(partner_terms(&pair), 7.5);
        assert_eq!(partner_terms(&CrosslinkMatch { partner_margin: -4.0, ..pair.clone() }), -4.0, "a better other partner costs");
        assert_eq!(partner_terms(&CrosslinkMatch { partner_margin: 35.0, ..pair.clone() }), PARTNER_MARGIN_CAP);
        let alone = CrosslinkMatch { partners: 1, partner_margin: f32::NAN, ..pair.clone() };
        assert_eq!(partner_terms(&alone), PARTNER_MARGIN_CAP, "no other partner");
        // MS-cleavable linkers: the doublet's two stub peaks, then the partner's
        assert_eq!(partner_terms(&CrosslinkMatch { stub_peaks: 2, ..pair.clone() }), 7.5);
        assert_eq!(partner_terms(&CrosslinkMatch { stub_peaks: 5, ..pair.clone() }), 7.5 + 3.0 * PARTNER_STUB_PEAK);
        // not measured, or not a pair
        assert_eq!(partner_terms(&CrosslinkMatch { partners: 0, ..pair.clone() }), 0.0);
        let looped = CrosslinkMatch { partner_margin: 7.5, ..csm(40.0, TT, LinkKind::Loop, 1, None) };
        assert_eq!(partner_terms(&looped), 0.0);
        // the rank score adds it once the FDR has set `partner_bonus`
        assert_eq!(rank_score(&pair), 30.0);
        assert_eq!(rank_score(&CrosslinkMatch { partner_bonus: 7.5, ..pair.clone() }), 37.5);
        assert_eq!(rank_score(&CrosslinkMatch { partner_bonus: 7.5, ..looped }), 40.0, "loop-links: the hyperscore");
    }

    /// Pairs are ranked by their partner's evidence only when that accepts at
    /// least 10% more two-peptide crosslinks at 1%. 100 strong targets, two
    /// decoys, and weak targets below both decoys whose partners lead their
    /// spectra's other partners by 10, against none for the others.
    #[test]
    fn partner_evidence_ranks_pairs_only_where_it_helps() {
        use PairClass::*;
        let pair = |score: f64, class, alpha, margin: f32| CrosslinkMatch {
            alpha_score: score,
            beta_score: score,
            partners: 2,
            partner_margin: margin,
            ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 1000))
        };
        let search = |weak: u32| {
            let mut m: Vec<CrosslinkMatch> = (0..100).map(|i| pair(60.0 + i as f64 * 0.1, TT, i, 0.0)).collect();
            m.push(pair(46.0, TD, 200, 0.0));
            m.push(pair(45.0, TD, 201, 0.0));
            m.extend((0..weak).map(|j| pair(41.0 + j as f64 * 0.1, TT, 300 + j, 10.0)));
            m
        };
        // 15 weak targets: 115 crosslinks against 100, the partner's evidence ranks
        let mut m = search(15);
        let counts = crosslink_fdr(&mut m);
        assert_eq!((counts.pair_score, counts.pairs, counts.pairs_other), (PairScore::Partner, 115, 100));
        assert!(m[102..].iter().all(|x| x.partner_bonus == 10.0 && x.accepted(0.01)), "above both decoys");
        assert_eq!(rank_score(&m[102]), 51.0);
        assert!(m[..102].iter().all(|x| x.partner_bonus == 0.0));
        assert!(m[100..102].iter().all(|x| x.spectrum_q > 0.0));
        // the same choice with the precursor windows (all matches at 0 ppm, inside)
        let mut windowed = search(15);
        let (counts, windows) = assign_q_values_in_window(&mut windowed);
        assert_eq!((windows.len(), counts.pair_score, counts.pairs), (1, PairScore::Partner, 115));

        // 5 weak targets: 105 against 100, a near tie; the weaker peptide ranks
        let mut m = search(5);
        let counts = crosslink_fdr(&mut m);
        assert_eq!((counts.pair_score, counts.pairs, counts.pairs_other), (PairScore::Weaker, 100, 105));
        assert!(m.iter().all(|x| x.partner_bonus == 0.0));
        assert!(m[102..].iter().all(|x| !x.accepted(0.01)), "below both decoys: 2 / 105");
        assert_eq!(assign_q_values(&mut m), (counts.csms, counts.unique));

        // no partner evidence measured (`partners` 0): one ranking, as before
        let mut plain: Vec<CrosslinkMatch> = search(15).into_iter().map(|x| CrosslinkMatch { partners: 0, ..x }).collect();
        let counts = crosslink_fdr(&mut plain);
        assert_eq!((counts.pair_score, counts.pairs, counts.pairs_other), (PairScore::Weaker, 100, 100));
    }

    /// The retention-time model counts a peptide's residues, oxidised
    /// methionine apart; other modifications count as their residue
    #[test]
    fn rt_composition_of_a_peptide() {
        let mut mods = Modifications::default();
        let ox = mods.insert(OXIDATION, None).unwrap();
        let cam = mods.insert(57.021465, None).unwrap();
        let mut p = peptide("AMKCMR", "P1", Position::Internal);
        let mut sites: Vec<Option<crate::modification::ModId>> = p.modifications.to_vec();
        sites[3] = Some(cam);
        sites[4] = Some(ox);
        p.modifications = sites.into_boxed_slice();
        let c = rt_composition(&p, &mods);
        let at = |r: u8| c[RT_RESIDUES.iter().position(|&x| x == r).unwrap()];
        assert_eq!((at(b'A'), at(b'M'), at(b'K'), at(b'C'), at(b'R')), (1, 1, 1, 1, 1));
        assert_eq!(c[RT_COUNTS - 1], 1, "the oxidised methionine");
        assert_eq!(c.iter().map(|&x| x as u32).sum::<u32>(), 6);
    }

    /// The retention-time check: a model learned from the accepted pairs
    /// predicts every pair; a match more than RT_OUTLIER_SIGMAS off keeps its
    /// row with q = 1, the others keep their q-values; too few confident pairs
    /// and nothing is checked
    #[test]
    fn retention_time_check_sets_far_off_matches_aside() {
        use PairClass::*;
        // retention time follows the residues: 10 min, + 2 per A, + 5 per W
        let rt_of = |a: u8, w: u8| 10.0 + 2.0 * a as f32 + 5.0 * w as f32;
        let pair = |i: u32, a: u8, w: u8, rt: f32, class| {
            let mut composition = [0u8; RT_COUNTS];
            composition[0] = a;
            composition[18] = w;
            CrosslinkMatch {
                spec_id: format!("scan={i}"),
                composition,
                rt,
                spectrum_q: 0.001,
                crosslink_q: 0.001,
                ..csm(50.0, class, LinkKind::Inter, i, Some(i + 10_000))
            }
        };
        let mut m: Vec<CrosslinkMatch> = (0..200u32)
            .map(|i| {
                let (a, w) = ((i % 7) as u8, (i % 5) as u8);
                let noise = ((i * 37 % 11) as f32 - 5.0) * 0.1;
                pair(i, a, w, rt_of(a, w) + noise, TT)
            })
            .collect();
        // an accepted target and a decoy 30 min off; a loop-link is not checked
        m.push(pair(500, 3, 2, rt_of(3, 2) + 30.0, TT));
        m.push(CrosslinkMatch { spectrum_q: 0.5, crosslink_q: 0.5, ..pair(501, 1, 1, rt_of(1, 1) - 30.0, TD) });
        m.push(CrosslinkMatch { rt: 999.0, spectrum_q: 0.001, crosslink_q: 0.001, ..csm(40.0, TT, LinkKind::Loop, 600, None) });

        let check = retention_time_check(&mut m).expect("201 confident pairs");
        assert_eq!((check.pairs, check.runs, check.own_models), (201, 1, 1));
        assert_eq!((check.outliers, check.unique_lost), (1, 1));
        // the outlier is an accepted pair too, and lowers the correlation
        assert!(check.sigma.1 < 1.0 && check.r.0 > 0.95, "{check:?}");
        assert!(m[200].rt_error > RT_OUTLIER_SIGMAS && (m[200].spectrum_q, m[200].crosslink_q) == (1.0, 1.0));
        assert!(m[201].rt_error < -RT_OUTLIER_SIGMAS && m[201].spectrum_q == 1.0, "decoys alike");
        assert!(m[..200].iter().all(|x| x.rt_error.abs() <= RT_OUTLIER_SIGMAS && x.accepted(0.01)));
        // within 1 min: the curve that predicts this half was learned on the
        // predictions of a linear model the outlier helped to fit
        assert!((m[0].rt_predicted - rt_of(0, 0)).abs() < 1.0, "{}", m[0].rt_predicted);
        assert!(m[202].accepted(0.01) && m[202].rt_error == 0.0, "the loop-link is untouched");

        // fewer than RT_MIN_PAIRS confident pairs: nothing is checked
        let mut few: Vec<CrosslinkMatch> = m[..50].iter().cloned().collect();
        assert!(retention_time_check(&mut few).is_none());
    }

    /// The curve on the linear prediction: points of equal prediction pool
    /// first, then adjacent blocks whose means decrease; straight lines
    /// between the blocks' means, flat beyond the ends
    #[test]
    fn rt_curve_pools_violators_and_is_flat_beyond_the_ends() {
        let curve = RtCurve::fit(vec![(4.0, 5.0), (2.0, 3.0), (1.0, 1.0), (3.0, 1.0), (2.0, 1.0)]);
        // (2, 3) and (2, 1) pool to (2, 2); (3, 1) lies below and pools with it
        let close = |a: &[f64], b: &[f64]| a.len() == b.len() && a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-12);
        assert!(close(&curve.centres, &[1.0, 7.0 / 3.0, 4.0]), "{curve:?}");
        assert!(close(&curve.values, &[1.0, 5.0 / 3.0, 5.0]), "{curve:?}");
        assert!((curve.at(3.0) - 3.0).abs() < 1e-12);
        assert_eq!((curve.at(-10.0), curve.at(1.0), curve.at(4.0), curve.at(99.0)), (1.0, 1.0, 5.0, 5.0));
        assert_eq!(RtCurve::default().at(7.5), 7.5, "no curve: the prediction itself");
    }

    /// Long pairs elute earlier than their residues add up to: the curve
    /// learns it, so none of them is set aside, while a match far off still is
    #[test]
    fn retention_time_check_follows_a_curved_gradient() {
        use PairClass::*;
        // the residues add up (2 min per A, 3 per W), but the gradient flattens
        let rt_of = |a: u8, w: u8| {
            let sum = 10.0 + 2.0 * a as f32 + 3.0 * w as f32;
            if sum <= 40.0 {
                sum
            } else {
                40.0 + 0.25 * (sum - 40.0)
            }
        };
        let pair = |i: u32, a: u8, w: u8, rt: f32| {
            let mut composition = [0u8; RT_COUNTS];
            composition[0] = a;
            composition[18] = w;
            CrosslinkMatch {
                spec_id: format!("scan={i}"),
                composition,
                rt,
                spectrum_q: 0.001,
                crosslink_q: 0.001,
                ..csm(50.0, TT, LinkKind::Inter, i, Some(i + 10_000))
            }
        };
        let mut m: Vec<CrosslinkMatch> = (0..800u32)
            .map(|i| {
                let (a, w) = ((i % 13) as u8, (i % 11) as u8);
                let noise = ((i * 37 % 11) as f32 - 5.0) * 0.1;
                pair(i, a, w, rt_of(a, w) + noise)
            })
            .collect();
        // a match 20 min off, below the 1% threshold
        m.push(CrosslinkMatch { spectrum_q: 0.5, crosslink_q: 0.5, ..pair(900, 6, 5, rt_of(6, 5) + 20.0) });
        let check = retention_time_check(&mut m).expect("800 confident pairs");
        assert_eq!((check.pairs, check.outliers), (800, 0), "{check:?}");
        assert!(m[800].rt_error > RT_OUTLIER_SIGMAS && m[800].spectrum_q == 1.0);
        assert!(m[..800].iter().all(|x| x.rt_error.abs() <= RT_OUTLIER_SIGMAS && x.accepted(0.01)));
        // the longest pair, (12, 10): 64 min by its residues, 46 by the gradient
        let longest = m.iter().find(|x| x.composition[0] == 12 && x.composition[18] == 10).expect("a (12, 10) pair");
        assert!((longest.rt_predicted - rt_of(12, 10)).abs() < 2.0, "{}", longest.rt_predicted);
    }

    /// Only each spectrum's best match takes part in the FDR: the others
    /// (`report_psms` above 1) get q-values of 1 and change nothing else
    #[test]
    fn only_rank_one_matches_take_part_in_the_fdr() {
        use PairClass::*;
        let pair = |score: f64, class, alpha, rank| CrosslinkMatch { alpha_score: score, beta_score: score, rank, ..csm(2.0 * score, class, LinkKind::Inter, alpha, Some(alpha + 1000)) };
        let mut m: Vec<CrosslinkMatch> = (0..50).map(|i| pair(50.0 + i as f64, TT, i, 1)).collect();
        assert_eq!(assign_q_values(&mut m), (50, 50));
        // each spectrum's second match, as strong as the best: decoys and targets
        for i in 0..50 {
            m.push(pair(60.0 + i as f64, if i % 2 == 0 { TD } else { TT }, 100 + i, 2));
        }
        assert_eq!(assign_q_values(&mut m), (50, 50), "the second matches change nothing");
        assert!(m[..50].iter().all(|x| x.spectrum_q == 0.0 && x.crosslink_q == 0.0));
        assert!(m[50..].iter().all(|x| x.spectrum_q == 1.0 && x.crosslink_q == 1.0 && !x.accepted(0.5)));
    }

    /// `delta_next` is the lead over the next other crosslink among all of a
    /// spectrum's candidates, whatever `report_psms` keeps
    #[test]
    fn delta_next_is_the_lead_over_the_next_other_crosslink() {
        use PairClass::*;
        // best first: one crosslink at two precursors, then two others
        let sorted = vec![
            csm(50.0, TT, LinkKind::Inter, 1, Some(2)),
            csm(48.0, TT, LinkKind::Inter, 2, Some(1)),
            csm(45.0, TT, LinkKind::Inter, 3, Some(4)),
            csm(40.0, TT, LinkKind::Loop, 5, None),
        ];
        assert_eq!(leads_over_next(&sorted, 1), vec![5.0], "the same crosslink again is no alternative");
        assert_eq!(leads_over_next(&sorted, 3), vec![5.0, 3.0, 5.0]);
        assert_eq!(leads_over_next(&sorted[3..], 1), vec![40.0], "nothing else: the hyperscore");
    }

    /// A pair's partner evidence: the other partners of its alpha among all
    /// of the spectrum's candidates, either chain order, each by its best
    /// chain score
    #[test]
    fn partner_evidence_of_a_pair() {
        use PairClass::*;
        let pair = |joint: f64, alpha: u32, a: f64, beta: u32, b: f64| CrosslinkMatch {
            alpha_score: a,
            beta_score: b,
            ..csm(joint, TT, LinkKind::Inter, alpha, Some(beta))
        };
        // best first: 1-2 (partner 2 at 20); partner 3 of peptide 1 twice (12,
        // 14); peptide 1 as the weaker chain of 4 (partner 4 at 15); 1-2 again
        // at another precursor; an unrelated pair; a loop-link of peptide 1
        let sorted = vec![
            pair(50.0, 1, 30.0, 2, 20.0),
            pair(45.0, 1, 30.0, 3, 12.0),
            pair(44.0, 4, 15.0, 1, 14.5),
            pair(43.0, 1, 29.0, 3, 14.0),
            pair(42.0, 1, 28.0, 2, 19.0),
            pair(41.0, 5, 25.0, 6, 16.0),
            csm(40.0, TT, LinkKind::Loop, 1, None),
        ];
        let stats = partner_stats(&sorted, 7);
        // 1-2: others 3 (best 14) and 4 (15)
        assert_eq!(stats[0].partners, 3);
        assert!((stats[0].margin - 5.0).abs() < 1e-6, "{:?}", stats[0]);
        assert!((stats[0].mean - 14.5).abs() < 1e-6);
        assert!((stats[0].sd - 0.5f32.sqrt()).abs() < 1e-6);
        // 1-3 trails partner 2 (20): a negative margin
        assert_eq!(stats[1].partners, 3);
        assert!((stats[1].margin - (12.0 - 20.0)).abs() < 1e-6);
        // 5-6: no other partner of 5
        assert_eq!(stats[5].partners, 1);
        assert!(stats[5].margin.is_nan() && stats[5].mean.is_nan() && stats[5].sd.is_nan());
        // not a pair
        assert_eq!(stats[6].partners, 0);
        assert!(stats[6].margin.is_nan());
        // only the kept ones
        assert_eq!(partner_stats(&sorted, 1).len(), 1);
    }

    #[test]
    fn assign_q_values_groups_and_collapses_links() {
        use PairClass::*;
        let mut m = vec![
            csm(50.0, TT, LinkKind::Inter, 1, Some(2)),
            csm(48.0, TT, LinkKind::Inter, 2, Some(1)), // same link, other chain order
            csm(40.0, TT, LinkKind::Inter, 3, Some(4)),
            csm(10.0, TD, LinkKind::Inter, 5, Some(6)),
        ];
        for x in &mut m {
            x.beta_site = 1;
            x.alpha_site = 1;
        }
        let (csms, links) = assign_q_values(&mut m);
        assert_eq!(csms, 3);
        assert_eq!(links, 2, "first two CSMs describe the same crosslink");
        assert_eq!(m[0].crosslink_q, m[1].crosslink_q);
        assert!(m[3].spectrum_q >= m[0].spectrum_q);
    }

    fn disulfide() -> CrosslinkSettings {
        CrosslinkSettings { reagent: Some(Reagent::Disulfide), ..Default::default() }
    }

    /// Two cysteine peptides and the distractors (which have no cysteine)
    fn disulfide_fixture() -> (IndexedDatabase, Peptide, Peptide) {
        let a = peptide("GLECVSTAAMQR", "PROT_A", Position::Internal);
        let b = peptide("TDYHFPNEWCLIR", "PROT_B", Position::Internal);
        let mut targets = distractors(400);
        targets.push(a.clone());
        targets.push(b.clone());
        (database(targets), a, b)
    }

    fn pair_of(db: &IndexedDatabase, hit: &CrosslinkMatch) -> Vec<(String, usize)> {
        let seq = |ix: PeptideIx| String::from_utf8(db[ix].sequence.to_vec()).unwrap();
        let mut found = vec![(seq(hit.alpha), hit.alpha_site as usize), (seq(hit.beta.unwrap()), hit.beta_site as usize)];
        found.sort();
        found
    }

    #[test]
    fn disulfide_preset_links_cysteines() {
        let cfg = disulfide();
        assert!(cfg.validate().is_ok());
        assert!((cfg.linker_mass() - DISULFIDE).abs() < 1e-6);
        assert!(!cfg.is_cleavable() && !cfg.is_heterobifunctional());
        // cysteines, whatever `residues` (K by default) and `protein_nterm` say
        assert_eq!((cfg.link_residues(), cfg.links_protein_nterm()), ("C", false));
        assert_eq!(cfg.link_site_spec(), "C");
        // a protein N-terminal peptide: neither its K nor its N-terminus, but
        // every cysteine, its last residue too (a disulfide blocks no protease)
        let p = peptide("KCAGCEC", "P", Position::Nterm);
        assert_eq!(cfg.link_sites(&p), vec![1, 4, 6]);
        assert!(!AmineFavor::of(&cfg).any());
        assert_eq!(cfg.proforma_linker(), "Formula:H-2");
        assert_eq!(cfg.linker_composition(), (0, 0));
        assert_eq!(cfg.linker_formula(), Some("H(-2)"));
        // the peptides a broken bond releases, as the pair's diagnostic ions
        let ions = cfg.linker_ions();
        let names: Vec<&str> = ions.iter().map(|i| i.name.as_str()).collect();
        assert_eq!(names, ["P", "P-2H", "P+S", "P-H2S", "P-H"]);
        assert!(ions.iter().all(|i| i.kind == LinkerIonKind::Partner && i.bonus == 0.0));
        // each cleavage's two forms make up the bond; ETD's hold a hydrogen more
        assert!((CLEAVED_CYSTEINE[0] + CLEAVED_CYSTEINE[1] - DISULFIDE).abs() < 1e-4);
        assert!((CLEAVED_CYSTEINE[2] + CLEAVED_CYSTEINE[3] - DISULFIDE).abs() < 1e-4);
        assert!((RELEASED_CYSTEINE[0] + RELEASED_CYSTEINE[1] - DISULFIDE - HYDROGEN).abs() < 1e-4);
        // the forms the scoring matches: none by default (the intact bond's ions
        // only), the broken bond's on request, ETD's with the ETD search
        assert!(cfg.cleaved_cysteine_forms().is_empty());
        let on = CrosslinkSettings { cleaved_disulfide_ions: true, ..disulfide() };
        assert_eq!(on.cleaved_cysteine_forms(), CLEAVED_CYSTEINE.to_vec());
        let etd = CrosslinkSettings { disulfide_etd: true, ..disulfide() };
        assert!(etd.validate().is_ok());
        assert_eq!(etd.cleaved_cysteine_forms(), RELEASED_CYSTEINE.to_vec());
        let both = CrosslinkSettings { disulfide_etd: true, cleaved_disulfide_ions: true, ..disulfide() };
        assert_eq!(both.cleaved_cysteine_forms(), vec![0.0, -HYDROGEN, -2.01565, 31.97207, -33.98772]);
        // other reagents: none of it, and no ETD search
        assert!(CrosslinkSettings::default().cleaved_cysteine_forms().is_empty());
        let err = CrosslinkSettings { disulfide_etd: true, ..Default::default() }.validate().unwrap_err();
        assert!(err.contains("disulfide"), "{err}");
        // the configuration
        let read: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "disulfide", "disulfide_etd": true}"#).unwrap();
        assert_eq!(read.reagent, Some(Reagent::Disulfide));
        assert!(read.disulfide_etd && !read.cleaved_disulfide_ions);
    }

    #[test]
    fn broken_bond_ions_add_to_a_disulfide_pair() {
        let (db, a, b) = disulfide_fixture();
        let sc = scorer(&db);
        let kinds = [Kind::B, Kind::Y];
        // the intact pair's fragments, and those of each peptide whose cysteine
        // kept a thioaldehyde or a persulfide when the bond broke
        let mut ions = chain_ions(&a, &db.modifications, &kinds, Link::Single { site: 3, shift: b.monoisotopic + DISULFIDE });
        ions.extend(chain_ions(&b, &db.modifications, &kinds, Link::Single { site: 9, shift: a.monoisotopic + DISULFIDE }));
        let broken = [CLEAVED_CYSTEINE[1], CLEAVED_CYSTEINE[2]];
        ions.extend(site_form_ions(&a, &db.modifications, &kinds, 3, &broken));
        ions.extend(site_form_ions(&b, &db.modifications, &kinds, 9, &broken));
        let query = spectrum(a.monoisotopic + b.monoisotopic + DISULFIDE, 3, &ions);

        let search = |cfg: &CrosslinkSettings| {
            let hits = CrosslinkScorer::new(&sc, cfg).score(&query);
            assert_eq!(hits.len(), 1, "{hits:?}");
            assert_eq!(pair_of(&db, &hits[0]), vec![("GLECVSTAAMQR".to_string(), 3), ("TDYHFPNEWCLIR".to_string(), 9)]);
            hits.into_iter().next().unwrap()
        };
        let cfg = CrosslinkSettings { cleaved_disulfide_ions: true, ..disulfide() };
        let on = search(&cfg);
        let off = search(&disulfide());
        assert!(
            on.alpha_matched + on.beta_matched > off.alpha_matched + off.beta_matched + 10,
            "on {} + {}, off {} + {}",
            on.alpha_matched,
            on.beta_matched,
            off.alpha_matched,
            off.beta_matched
        );
        assert!(on.hyperscore > off.hyperscore);
        // the intact ions are the linked ones either way
        assert_eq!(on.alpha_linked + on.beta_linked, off.alpha_linked + off.beta_linked);
        // the annotated fragments show the broken bond's forms
        let fragments = CrosslinkScorer::new(&sc, &cfg).annotate(&query, &on);
        for form in broken {
            assert!(fragments.iter().any(|f| (f.shift - form).abs() < 1e-4), "no fragment with {form}");
        }
    }

    /// An ETD spectrum of a disulfide-linked pair: the two released peptides
    /// (A with a thiol, B with a thiyl radical, at charges 1 and 2), and each
    /// peptide's fragments with its cysteine in that form; no fragment keeps
    /// the bond
    fn etd_spectrum(db: &IndexedDatabase, a: &Peptide, b: &Peptide, released: bool) -> ProcessedSpectrum {
        let kinds = [Kind::B, Kind::Y];
        let [thiol, thiyl] = RELEASED_CYSTEINE;
        let mut ions = chain_ions(a, &db.modifications, &kinds, Link::Single { site: 3, shift: thiol });
        ions.extend(chain_ions(b, &db.modifications, &kinds, Link::Single { site: 9, shift: thiyl }));
        if released {
            ions.push((Kind::Y, a.monoisotopic + thiol));
            ions.push((Kind::Y, b.monoisotopic + thiyl));
        }
        spectrum(a.monoisotopic + b.monoisotopic + DISULFIDE, 3, &ions)
    }

    #[test]
    fn etd_finds_a_disulfide_from_its_released_peptides() {
        let (db, a, b) = disulfide_fixture();
        let sc = scorer(&db);
        let query = etd_spectrum(&db, &a, &b, true);
        let etd = CrosslinkSettings { disulfide_etd: true, ..disulfide() };
        let hits = CrosslinkScorer::new(&sc, &etd).score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        let hit = &hits[0];
        assert_eq!(hit.kind, LinkKind::Inter);
        assert_eq!(hit.class, PairClass::TT);
        assert_eq!(pair_of(&db, hit), vec![("GLECVSTAAMQR".to_string(), 3), ("TDYHFPNEWCLIR".to_string(), 9)]);
        assert!(hit.precursor_ppm.abs() < 1.0, "ppm {}", hit.precursor_ppm);
        // both released peptides seen; no fragment kept the bond
        assert_eq!(hit.stub_peaks, 2);
        assert_eq!((hit.alpha_linked, hit.beta_linked), (0, 0));
        assert!(hit.stub_intensity > 0.0 && hit.stub_intensity < 1.0, "{}", hit.stub_intensity);
        // the released peptides are diagnostic ions too: P (thiol) and P-H (thiyl)
        let names: Vec<String> = etd.linker_ions().into_iter().map(|i| i.name).collect();
        let bit = |name: &str| 1u32 << names.iter().position(|n| n == name).unwrap();
        assert_ne!(hit.diagnostic & bit("P"), 0);
        assert_ne!(hit.diagnostic & bit("P-H"), 0);

        // the HCD search needs fragments that keep the bond
        let hcd = CrosslinkScorer::new(&sc, &disulfide()).score(&query);
        assert!(hcd.iter().all(|m| m.kind != LinkKind::Inter), "{hcd:?}");
        // and the ETD search a released peptide
        let unreleased = etd_spectrum(&db, &a, &b, false);
        let none = CrosslinkScorer::new(&sc, &etd).score(&unreleased);
        assert!(none.iter().all(|m| m.kind != LinkKind::Inter), "{none:?}");
    }

    #[test]
    fn opened_ring_ions_hold_one_cysteine() {
        let p = peptide("AGCPPCAGK", "P", Position::Internal);
        let mods = Modifications::default();
        let forms = CLEAVED_CYSTEINE;
        let both = [DISULFIDE + HYDROGEN];
        let ions = opened_ring_ions(&p, &mods, &[Kind::B], 2, 5, &forms, &both);
        // b3 to b5 hold the first cysteine only, b6 to b8 both
        let plain: Vec<f32> = IonSeries::new(&p, Kind::B, &mods).map(|i| i.monoisotopic_mass).collect();
        assert_eq!(ions.len(), 3 * forms.len() + 3 * both.len());
        assert!(ions.iter().any(|&(_, m)| (m - (plain[2] + CLEAVED_CYSTEINE[1])).abs() < 1e-3));
        assert!(ions.iter().any(|&(_, m)| (m - (plain[5] + DISULFIDE + HYDROGEN)).abs() < 1e-3));
        assert!(ions.iter().all(|&(_, m)| (m - plain[0]).abs() > 1.0 && (m - plain[1]).abs() > 1.0));
        // y ions: y4 to y6 (residues 3 to 8 and up) hold the second only
        let y = opened_ring_ions(&p, &mods, &[Kind::Y], 2, 5, &forms, &[]);
        assert_eq!(y.len(), 3 * forms.len());
    }

    #[test]
    fn etd_opens_a_disulfide_loop() {
        // a loop-link between C5 and C15 (0-based 4 and 14), with flanking sequence
        let l = peptide("AEFGCDSTWKLMNPCSTVKGYEDFAR", "PROT_L", Position::Internal);
        let mut targets = distractors(400);
        targets.push(l.clone());
        let db = database(targets);
        let sc = scorer(&db);
        let kinds = [Kind::B, Kind::Y];
        // the ring opened by ETD: no fragment carries the intact bond; those
        // inside the ring hold one cysteine (a thiol or a thiyl radical), those
        // holding both carry a hydrogen more than the bond
        let [thiol, thiyl] = RELEASED_CYSTEINE;
        // the ions outside the ring
        let mut ions: Vec<(Kind, f32)> = Vec::new();
        for kind in kinds {
            for (idx, ion) in IonSeries::new(&l, kind, &db.modifications).enumerate() {
                if (kind == Kind::B && idx < 4) || (kind == Kind::Y && idx >= 14) {
                    ions.push((kind, ion.monoisotopic_mass));
                }
            }
        }
        ions.extend(opened_ring_ions(&l, &db.modifications, &kinds, 4, 14, &[thiol, thiyl], &[thiol + thiyl]));
        let query = spectrum(l.monoisotopic + DISULFIDE, 3, &ions);
        let etd = CrosslinkSettings { disulfide_etd: true, ..disulfide() };
        let hits = CrosslinkScorer::new(&sc, &etd).score(&query);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].kind, LinkKind::Loop);
        assert_eq!((hits[0].alpha_site, hits[0].beta_site), (4, 14));
        assert!(hits[0].alpha_linked >= etd.min_linked_peaks, "{:?}", hits[0]);
        // the HCD search wants fragments that keep the bond (without isotope
        // peaks: an opened ring's ions, a hydrogen heavier, sit within 5 mDa
        // of the intact ring's second isotope peaks)
        let hcd = CrosslinkSettings { fragment_isotopes: Some(false), ..disulfide() };
        let hcd = CrosslinkScorer::new(&sc, &hcd).score(&query);
        assert!(hcd.is_empty(), "{hcd:?}");
    }

    #[test]
    fn heavy_fragments_reach_their_most_intense_isotope() {
        // up to the averagine envelope's mode: none below 924 Da, one to 2,770, ...
        assert_eq!(fragment_isotope_steps(500.0), 0);
        assert_eq!(fragment_isotope_steps(920.0), 0);
        assert_eq!(fragment_isotope_steps(930.0), 1);
        assert_eq!(fragment_isotope_steps(2700.0), 1);
        assert_eq!(fragment_isotope_steps(2800.0), 2);
        assert_eq!(fragment_isotope_steps(5000.0), 3);
        assert_eq!(fragment_isotope_steps(50_000.0), 5);
        // on for disulfides unless set, off for other reagents unless set
        assert!(disulfide().matches_fragment_isotopes());
        assert!(!CrosslinkSettings::default().matches_fragment_isotopes());
        assert!(!CrosslinkSettings { fragment_isotopes: Some(false), ..disulfide() }.matches_fragment_isotopes());
        assert!(CrosslinkSettings { fragment_isotopes: Some(true), ..Default::default() }.matches_fragment_isotopes());
        let read: CrosslinkSettings = serde_json::from_str(r#"{"reagent": "dss", "fragment_isotopes": true}"#).unwrap();
        assert_eq!(read.fragment_isotopes, Some(true));
    }

    #[test]
    fn a_disulfide_pair_without_its_heavy_monoisotopic_peaks() {
        // a spectrum whose linked fragments (each carries the other peptide,
        // so all weigh over 1.2 kDa) show only their most intense isotope peak
        let (db, a, b) = disulfide_fixture();
        let sc = scorer(&db);
        let kinds = [Kind::B, Kind::Y];
        let mut ions = Vec::new();
        for (p, site, other) in [(&a, 3, &b), (&b, 9, &a)] {
            let plain = chain_ions(p, &db.modifications, &kinds, Link::Single { site, shift: 0.0 });
            let linked = chain_ions(p, &db.modifications, &kinds, Link::Single { site, shift: other.monoisotopic + DISULFIDE });
            for (plain, linked) in plain.into_iter().zip(linked) {
                if plain == linked {
                    ions.push(plain);
                } else {
                    let (kind, mass) = linked;
                    ions.push((kind, mass + fragment_isotope_steps(mass) as f32 * NEUTRON));
                }
            }
        }
        let query = spectrum(a.monoisotopic + b.monoisotopic + DISULFIDE, 3, &ions);
        let on = CrosslinkScorer::new(&sc, &disulfide()).score(&query);
        assert_eq!(on.len(), 1, "{on:?}");
        assert_eq!(pair_of(&db, &on[0]), vec![("GLECVSTAAMQR".to_string(), 3), ("TDYHFPNEWCLIR".to_string(), 9)]);
        assert!(on[0].alpha_linked >= 2 && on[0].beta_linked >= 2, "{:?}", on[0]);
        // the annotated fragments are the isotope peaks matched
        let fragments = CrosslinkScorer::new(&sc, &disulfide()).annotate(&query, &on[0]);
        let linked: Vec<&LinkedFragment> = fragments.iter().filter(|f| f.linked).collect();
        assert!(!linked.is_empty());
        assert!(linked.iter().all(|f| query.masses.iter().any(|&m| (f.mz - PROTON - m).abs() < 0.02)), "{linked:?}");
        // without them, no linked fragment is seen and the pair is not reported
        let off = CrosslinkSettings { fragment_isotopes: Some(false), ..disulfide() };
        let hits = CrosslinkScorer::new(&sc, &off).score(&query);
        assert!(hits.iter().all(|m| m.kind != LinkKind::Inter), "{hits:?}");
    }
}
