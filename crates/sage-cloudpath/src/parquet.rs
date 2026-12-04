//! Use the low-level `parquet` file writer API to serialize Sage results
//!
//! Modifying the file formats here requires some digging into documentation
//! about Dremel definition and repetition levels and the Parquet file format
//! https://akshays-blog.medium.com/wrapping-head-around-repetition-and-definition-levels-in-dremel-powering-bigquery-c1a33c9695da
//! https://blog.twitter.com/engineering/en_us/a/2013/dremel-made-simple-with-parquet
//! https://github.com/apache/parquet-format/blob/master/LogicalTypes.md

#![cfg(feature = "parquet")]

use std::collections::HashMap;
use std::hash::BuildHasher;

use parquet::data_type::{BoolType, ByteArray, DoubleType, FloatType, Int64Type};
use parquet::file::writer::SerializedColumnWriter;
use parquet::{
    basic::ZstdLevel,
    data_type::{ByteArrayType, DataType, Int32Type},
    file::{properties::WriterProperties, writer::SerializedFileWriter},
    schema::types::Type,
};
use sage_core::database::IndexedDatabase;
use sage_core::ion_series::Kind;
use sage_core::lfq::{Peak, PrecursorId};
use sage_core::scoring::Feature;
use sage_core::tmt::TmtQuant;

/// The ion mobility columns: only for spectra that have ion mobility (timsTOF)
const MOBILITY_COLUMNS: [&str; 7] = [
    "ion_mobility",
    "predicted_mobility",
    "delta_mobility",
    "ccs",
    "ion_mobility_start",
    "ion_mobility_end",
    "ion_mobility_fwhm",
];

/// The schema of `results.sage.parquet`; without `ion_mobility` (Thermo,
/// Orbitrap data) it has none of the [`MOBILITY_COLUMNS`]
pub fn build_schema(ion_mobility: bool) -> Result<Type, parquet::errors::ParquetError> {
    let msg = r#"
        message schema {
            required int64 psm_id;
            required byte_array filename (utf8);
            required byte_array scannr (utf8);
            required byte_array peptide (utf8);
            required byte_array stripped_peptide (utf8);
            required byte_array proteins (utf8);
            required byte_array protein_groups (utf8);
            required int32 num_proteins;
            required int32 num_protein_groups;
            required int32 rank;
            required boolean is_decoy;
            required float expmass;
            required float calcmass;
            required int32 charge;
            required double exp_mz;
            required double calc_mz;
            required int32 peptide_len;
            required int32 missed_cleavages;
            required boolean semi_enzymatic;
            required float ms2_intensity;
            required float isotope_error;
            required float precursor_ppm;
            required float fragment_ppm;
            required float hyperscore;
            required float delta_next;
            required float delta_best;
            required float rt;
            required float aligned_rt;
            required float predicted_rt;
            required float delta_rt_model;
            required float ion_mobility;
            required float predicted_mobility;
            required float delta_mobility;
            required float ccs;
            required float ion_mobility_start;
            required float ion_mobility_end;
            required float ion_mobility_fwhm;
            required int32 matched_peaks;
            required int32 longest_b;
            required int32 longest_y;
            required float longest_y_pct;
            required float matched_intensity_pct;
            required int32 scored_candidates;
            required float poisson;
            required float sage_discriminant_score;
            required float posterior_error;
            required float spectrum_q;
            required float peptide_q;
            required float protein_q;
            required float protein_group_q;
            optional group reporter_ion_intensity (LIST) {
                repeated group list {
                    optional float element;
                }
            }
        }
    "#;
    let msg: String = msg
        .lines()
        .filter(|line| ion_mobility || !MOBILITY_COLUMNS.iter().any(|c| line.trim() == format!("required float {c};")))
        .collect::<Vec<_>>()
        .join("\n");
    parquet::schema::parser::parse_message_type(&msg)
}

/// Caller must guarantee that `reporter_ions` is not an empty slice
fn write_reporter_ions(
    mut column: SerializedColumnWriter,
    features: &[Feature],
    reporter_ions: &[TmtQuant],
) -> parquet::errors::Result<()> {
    let mut scan_map = HashMap::new();

    for r in reporter_ions {
        scan_map.entry((r.file_id, &r.spec_id)).or_insert(r);
    }

    // Caller guarantees `reporter_ions` is not empty
    let channels = reporter_ions[0].peaks.len();

    // https://docs.rs/parquet/44.0.0/parquet/column/index.html
    // Using the low level API here is not very pleasant...
    let def_levels = vec![3; channels];
    let mut rep_levels = vec![1; channels];
    rep_levels[0] = 0;

    let col = column.typed::<FloatType>();
    for feature in features {
        if let Some(rs) = scan_map.get(&(feature.file_id, &feature.spec_id)) {
            col.write_batch(&rs.peaks, Some(&def_levels), Some(&rep_levels))?;
        } else {
            col.write_batch(&[], Some(&[0]), Some(&[0]))?;
        }
    }

    column.close()?;
    Ok(())
}

/// A precursor's m/z at `charge` from its neutral mass; NaN without a charge
fn mz(mass: f32, charge: u8) -> f64 {
    if charge == 0 {
        f64::NAN
    } else {
        sage_core::spectral_library::precursor_mz(mass as f64, charge)
    }
}

/// A precursor's CCS (Å²) from its 1/K0 at the m/z of `mass` and `charge`;
/// NaN without an ion mobility or a charge
fn ccs(ims: f32, mass: f32, charge: u8) -> f32 {
    if ims > 0.0 && charge > 0 {
        sage_core::spectrum::ccs(ims as f64, mz(mass, charge), charge) as f32
    } else {
        f32::NAN
    }
}

fn write_null_column(
    mut column: SerializedColumnWriter,
    length: usize,
) -> Result<usize, parquet::errors::ParquetError> {
    let levels = vec![0i16; length];
    let wrote = column
        .typed::<FloatType>()
        .write_batch(&[], Some(&levels), Some(&levels))?;
    column.close().map(|_| wrote)
}

pub fn serialize_features(
    features: &[Feature],
    reporter_ions: &[TmtQuant],
    filenames: &[String],
    database: &IndexedDatabase,
) -> Result<Vec<u8>, parquet::errors::ParquetError> {
    // the ion mobility columns only for spectra that have it (timsTOF)
    let ion_mobility = features.iter().any(|f| f.ims > 0.0);
    let schema = build_schema(ion_mobility)?;

    let options = WriterProperties::builder()
        .set_compression(parquet::basic::Compression::ZSTD(ZstdLevel::try_new(3)?))
        .build();

    let buf = Vec::new();
    let mut writer = SerializedFileWriter::new(buf, schema.into(), options.into())?;

    for features in features.chunks(65536) {
        let mut rg = writer.next_row_group()?;
        macro_rules! write_col {
            ($field:ident, $ty:ident) => {
                if let Some(mut col) = rg.next_column()? {
                    col.typed::<$ty>().write_batch(
                        &features
                            .iter()
                            .map(|f| f.$field as <$ty as DataType>::T)
                            .collect::<Vec<_>>(),
                        None,
                        None,
                    )?;
                    col.close()?;
                }
            };
            ($lambda:expr, $ty:ident) => {
                if let Some(mut col) = rg.next_column()? {
                    col.typed::<$ty>().write_batch(
                        &features.iter().map($lambda).collect::<Vec<_>>(),
                        None,
                        None,
                    )?;
                    col.close()?;
                }
            };
        }

        write_col!(|f: &Feature| f.psm_id as i64, Int64Type);
        write_col!(
            |f: &Feature| filenames[f.file_id].as_str().into(),
            ByteArrayType
        );
        write_col!(|f: &Feature| f.spec_id.as_str().into(), ByteArrayType);
        write_col!(
            |f: &Feature| database[f.peptide_idx]
                .display(&database.modifications)
                .to_string()
                .as_bytes()
                .into(),
            ByteArrayType
        );
        write_col!(
            |f: &Feature| database[f.peptide_idx].sequence.as_ref().into(),
            ByteArrayType
        );
        write_col!(
            |f: &Feature| database[f.peptide_idx]
                .proteins(&database.decoy_tag, database.generate_decoys)
                .as_str()
                .into(),
            ByteArrayType
        );
        write_col!(
            |f: &Feature| f.protein_groups.as_deref().unwrap_or("").into(),
            ByteArrayType
        );
        write_col!(
            |f: &Feature| database[f.peptide_idx].proteins.len() as i32,
            Int32Type
        );
        write_col!(num_protein_groups, Int32Type);
        write_col!(rank, Int32Type);
        write_col!(|f: &Feature| f.label == -1, BoolType);
        write_col!(expmass, FloatType);
        write_col!(calcmass, FloatType);
        write_col!(charge, Int32Type);
        // the precursor's m/z and the peptide's calculated m/z, as the TSV's
        write_col!(|f: &Feature| mz(f.expmass, f.charge), DoubleType);
        write_col!(|f: &Feature| mz(f.calcmass, f.charge), DoubleType);
        write_col!(peptide_len, Int32Type);
        write_col!(missed_cleavages, Int32Type);
        write_col!(
            |f: &Feature| database[f.peptide_idx].semi_enzymatic,
            BoolType
        );
        write_col!(ms2_intensity, FloatType);
        write_col!(isotope_error, FloatType);
        write_col!(delta_mass, FloatType);
        write_col!(average_ppm, FloatType);
        write_col!(hyperscore, FloatType);
        write_col!(delta_next, FloatType);
        write_col!(delta_best, FloatType);
        write_col!(rt, FloatType);
        write_col!(aligned_rt, FloatType);
        write_col!(predicted_rt, FloatType);
        write_col!(delta_rt_model, FloatType);
        if ion_mobility {
            write_col!(ims, FloatType);
            write_col!(predicted_ims, FloatType);
            write_col!(delta_ims_model, FloatType);
            // the precursor's CCS (A^2) and its peak along 1/K0, as the TSV's; NaN where unknown
            write_col!(|f: &Feature| ccs(f.ims, f.expmass, f.charge), FloatType);
            write_col!(|f: &Feature| f.ims_peak.map_or(f32::NAN, |p| p.start), FloatType);
            write_col!(|f: &Feature| f.ims_peak.map_or(f32::NAN, |p| p.end), FloatType);
            write_col!(|f: &Feature| f.ims_peak.map_or(f32::NAN, |p| p.fwhm), FloatType);
        }
        write_col!(matched_peaks, Int32Type);
        write_col!(longest_b, Int32Type);
        write_col!(longest_y, Int32Type);
        write_col!(longest_y_pct, FloatType);
        write_col!(matched_intensity_pct, FloatType);
        write_col!(scored_candidates, Int32Type);
        write_col!(poisson, FloatType);
        write_col!(discriminant_score, FloatType);
        write_col!(posterior_error, FloatType);
        write_col!(spectrum_q, FloatType);
        write_col!(peptide_q, FloatType);
        write_col!(protein_q, FloatType);
        write_col!(protein_group_q, FloatType);

        if let Some(col) = rg.next_column()? {
            if reporter_ions.is_empty() {
                write_null_column(col, features.len())?;
            } else {
                write_reporter_ions(col, features, reporter_ions)?;
            }
        }

        rg.close()?;
    }
    writer.into_inner()
}

pub fn build_matched_fragment_schema() -> parquet::errors::Result<Type> {
    let msg = r#"
        message schema {
            required int64 psm_id;
            required byte_array fragment_type (utf8);
            required int32 fragment_ordinals;
            required int32 fragment_charge;
            required float fragment_mz_experimental;
            required float fragment_mz_calculated;
            required float fragment_intensity;
        }
    "#;

    parquet::schema::parser::parse_message_type(msg)
}

pub fn serialize_matched_fragments(
    features: &[Feature],
) -> Result<Vec<u8>, parquet::errors::ParquetError> {
    let schema = build_matched_fragment_schema()?;

    let options = WriterProperties::builder()
        .set_compression(parquet::basic::Compression::ZSTD(ZstdLevel::try_new(3)?))
        .build();

    let buf = Vec::new();

    let mut writer = SerializedFileWriter::new(buf, schema.into(), options.into())?;

    for features in features.chunks(65536) {
        let mut rg = writer.next_row_group()?;

        if let Some(mut col) = rg.next_column()? {
            let psm_ids = features
                .iter()
                .flat_map(|f| {
                    std::iter::repeat(f.psm_id as i64).take(
                        f.fragments
                            .as_ref()
                            .map(|fragments| fragments.fragment_ordinals.len())
                            .unwrap_or_default(),
                    )
                })
                .collect::<Vec<_>>();

            col.typed::<Int64Type>().write_batch(&psm_ids, None, None)?;
            col.close()?;
        }

        if let Some(mut col) = rg.next_column()? {
            let fragment_types = features
                .iter()
                .flat_map(|f| {
                    f.fragments
                        .as_ref()
                        .map(|fragments| fragments.kinds.iter().copied())
                })
                .flatten()
                .map(|kind| match kind {
                    Kind::A => "a".as_bytes().into(),
                    Kind::B => "b".as_bytes().into(),
                    Kind::C => "c".as_bytes().into(),
                    Kind::X => "x".as_bytes().into(),
                    Kind::Y => "y".as_bytes().into(),
                    Kind::Z => "z".as_bytes().into(),
                    Kind::ZRadical => "z_radical".as_bytes().into(),
                })
                .collect::<Vec<ByteArray>>();

            col.typed::<ByteArrayType>()
                .write_batch(&fragment_types, None, None)?;
            col.close()?;
        }

        if let Some(mut col) = rg.next_column()? {
            let fragment_ordinals = features
                .iter()
                .flat_map(|f| {
                    f.fragments
                        .as_ref()
                        .map(|fragments| fragments.fragment_ordinals.iter().copied())
                })
                .flatten()
                .collect::<Vec<_>>();

            col.typed::<Int32Type>()
                .write_batch(&fragment_ordinals, None, None)?;
            col.close()?;
        }

        if let Some(mut col) = rg.next_column()? {
            let fragment_charge = features
                .iter()
                .flat_map(|f| {
                    f.fragments
                        .as_ref()
                        .map(|fragments| fragments.charges.iter().copied())
                })
                .flatten()
                .collect::<Vec<i32>>();

            col.typed::<Int32Type>()
                .write_batch(&fragment_charge, None, None)?;
            col.close()?;
        }

        if let Some(mut col) = rg.next_column()? {
            let fragment_mz_experimental = features
                .iter()
                .flat_map(|f| {
                    f.fragments
                        .as_ref()
                        .map(|fragments| fragments.mz_experimental.iter().copied())
                })
                .flatten()
                .collect::<Vec<_>>();

            col.typed::<FloatType>()
                .write_batch(&fragment_mz_experimental, None, None)?;
            col.close()?;
        }

        if let Some(mut col) = rg.next_column()? {
            let fragment_mz_calculated = features
                .iter()
                .flat_map(|f| {
                    f.fragments
                        .as_ref()
                        .map(|fragments| fragments.mz_calculated.iter().copied())
                })
                .flatten()
                .collect::<Vec<_>>();

            col.typed::<FloatType>()
                .write_batch(&fragment_mz_calculated, None, None)?;
            col.close()?;
        }

        if let Some(mut col) = rg.next_column()? {
            let fragment_intensity = features
                .iter()
                .flat_map(|f| {
                    f.fragments
                        .as_ref()
                        .map(|fragments| fragments.intensities.iter().copied())
                })
                .flatten()
                .collect::<Vec<_>>();

            col.typed::<FloatType>()
                .write_batch(&fragment_intensity, None, None)?;
            col.close()?;
        }

        rg.close()?;
    }

    writer.into_inner()
}

pub fn build_lfq_schema() -> parquet::errors::Result<Type> {
    let msg = r#"
        message schema {
            required byte_array peptide (utf8);
            required byte_array stripped_peptide (utf8);
            optional int32 charge;
            required byte_array proteins (utf8);
            required boolean is_decoy;
            required float q_value;
            required byte_array filename (utf8);
            required float intensity;
        }
    "#;
    parquet::schema::parser::parse_message_type(msg)
}

pub fn serialize_lfq<H: BuildHasher>(
    areas: &HashMap<(PrecursorId, bool), (Peak, Vec<f64>), H>,
    filenames: &[String],
    database: &IndexedDatabase,
) -> parquet::errors::Result<Vec<u8>> {
    let schema = build_lfq_schema()?;

    let options = WriterProperties::builder()
        .set_compression(parquet::basic::Compression::ZSTD(ZstdLevel::try_new(3)?))
        .build();

    let buf = Vec::new();
    let mut writer = SerializedFileWriter::new(buf, schema.into(), options.into())?;
    let mut rg = writer.next_row_group()?;

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|((id, _), _)| {
                let peptide_idx = match id {
                    PrecursorId::Combined(x) | PrecursorId::Charged((x, _)) => x,
                };
                let val = database[*peptide_idx]
                    .display(&database.modifications)
                    .to_string()
                    .as_bytes()
                    .into();
                std::iter::repeat(val).take(filenames.len())
            })
            .collect::<Vec<_>>();

        col.typed::<ByteArrayType>()
            .write_batch(&values, None, None)?;
        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|((id, _), _)| {
                let peptide_idx = match id {
                    PrecursorId::Combined(x) | PrecursorId::Charged((x, _)) => x,
                };
                let val = database[*peptide_idx].sequence.as_ref().into();
                std::iter::repeat(val).take(filenames.len())
            })
            .collect::<Vec<_>>();

        col.typed::<ByteArrayType>()
            .write_batch(&values, None, None)?;
        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let mut values = Vec::with_capacity(areas.len() * filenames.len());
        let mut def_levels = Vec::with_capacity(areas.len() * filenames.len());

        for (id, _) in areas.keys() {
            match id {
                PrecursorId::Combined(_) => {
                    def_levels.extend(std::iter::repeat(0).take(filenames.len()));
                }
                PrecursorId::Charged((_, charge)) => {
                    values.extend(std::iter::repeat(*charge as i32).take(filenames.len()));
                    def_levels.extend(std::iter::repeat(1).take(filenames.len()));
                }
            }
        }

        col.typed::<Int32Type>()
            .write_batch(&values, Some(&def_levels), None)?;
        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|((id, _), _)| {
                let peptide_idx = match id {
                    PrecursorId::Combined(x) | PrecursorId::Charged((x, _)) => x,
                };
                let val = database[*peptide_idx]
                    .proteins(&database.decoy_tag, database.generate_decoys)
                    .as_str()
                    .into();
                std::iter::repeat(val).take(filenames.len())
            })
            .collect::<Vec<_>>();

        col.typed::<ByteArrayType>()
            .write_batch(&values, None, None)?;
        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|((_, decoy), _)| std::iter::repeat(*decoy).take(filenames.len()))
            .collect::<Vec<_>>();

        col.typed::<BoolType>().write_batch(&values, None, None)?;
        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|(_, (peak, _))| std::iter::repeat(peak.q_value).take(filenames.len()))
            .collect::<Vec<_>>();

        col.typed::<FloatType>().write_batch(&values, None, None)?;
        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|(_, (_, values))| {
                (0..values.len()).map(|idx| filenames[idx].as_bytes().into())
            })
            .collect::<Vec<_>>();

        col.typed::<ByteArrayType>()
            .write_batch(&values, None, None)?;

        col.close()?;
    }

    if let Some(mut col) = rg.next_column()? {
        let values = areas
            .iter()
            .flat_map(|(_, (_, values))| values.iter().copied().map(|v| v as f32))
            .collect::<Vec<_>>();

        col.typed::<FloatType>().write_batch(&values, None, None)?;
        col.close()?;
    }

    rg.close()?;
    writer.into_inner()
}

#[cfg(test)]
mod test {
    use super::*;
    use parquet::file::reader::{FileReader, SerializedFileReader};
    use parquet::record::RowAccessor;

    /// `exp_mz` and `calc_mz` follow `charge`: the m/z of the masses at the
    /// match's charge, NaN without one
    #[test]
    fn features_carry_their_mz() {
        let builder: sage_core::database::Builder = serde_json::from_value(serde_json::json!({
            "fasta": "test.fasta",
            "enzyme": {"min_len": 4, "max_len": 30},
            "peptide_min_mass": 300.0,
        }))
        .unwrap();
        let fasta = sage_core::fasta::Fasta::parse(">sp|P11111|ONE_HUMAN\nMAGLEKVSTAAMQRCDKEFR\n".into(), "rev_", true);
        let db = builder.make_parameters().unwrap().build(fasta);
        assert!(!db.peptides.is_empty());
        let feature = Feature {
            peptide_idx: sage_core::database::PeptideIx(0),
            expmass: 2500.0,
            calcmass: 2500.001,
            charge: 4,
            label: 1,
            ..Default::default()
        };
        let no_charge = Feature { charge: 0, ..feature.clone() };
        let bytes = serialize_features(&[feature, no_charge], &[], &["run.mzML".to_string()], &db).unwrap();

        let path = std::env::temp_dir().join(format!("sage-parquet-mz-{}.parquet", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        let reader = SerializedFileReader::new(std::fs::File::open(&path).unwrap()).unwrap();
        let names: Vec<String> =
            reader.metadata().file_metadata().schema_descr().root_schema().get_fields().iter().map(|f| f.name().to_string()).collect();
        let at = names.iter().position(|n| n == "charge").unwrap();
        assert_eq!(&names[at + 1..at + 3], ["exp_mz", "calc_mz"]);
        // spectra without ion mobility (an Orbitrap mzML): none of its columns
        assert!(!names.iter().any(|n| MOBILITY_COLUMNS.contains(&n.as_str())), "{names:?}");
        let rows: Vec<_> = reader.get_row_iter(None).unwrap().map(|r| r.unwrap()).collect();
        let _ = std::fs::remove_file(&path);

        // (2500 + 4 x 1.0072764) / 4, and the f32 calculated mass alike
        let proton = sage_core::mass::PROTON as f64;
        assert!((rows[0].get_double(at + 1).unwrap() - 626.0072764).abs() < 1e-6);
        let calc = (2500.001f32 as f64 + 4.0 * proton) / 4.0;
        assert_eq!(rows[0].get_double(at + 2).unwrap(), calc);
        assert!(rows[1].get_double(at + 1).unwrap().is_nan() && rows[1].get_double(at + 2).unwrap().is_nan());
    }

    /// `ccs` and the peak's start, end and FWHM follow `delta_mobility`; NaN
    /// where unknown
    #[test]
    fn features_carry_their_mobility_peak() {
        let builder: sage_core::database::Builder = serde_json::from_value(serde_json::json!({
            "fasta": "test.fasta",
            "enzyme": {"min_len": 4, "max_len": 30},
            "peptide_min_mass": 300.0,
        }))
        .unwrap();
        let fasta = sage_core::fasta::Fasta::parse(">sp|P11111|ONE_HUMAN\nMAGLEKVSTAAMQRCDKEFR\n".into(), "rev_", true);
        let db = builder.make_parameters().unwrap().build(fasta);
        let peak = sage_core::spectrum::MobilityPeak { start: 0.95, end: 1.01, fwhm: 0.035 };
        let feature = Feature {
            peptide_idx: sage_core::database::PeptideIx(0),
            expmass: 2500.0,
            calcmass: 2500.001,
            charge: 4,
            label: 1,
            ims: 0.98,
            ims_peak: Some(peak),
            ..Default::default()
        };
        let thermo = Feature { ims: 0.0, ims_peak: None, ..feature.clone() };
        let bytes = serialize_features(&[feature, thermo], &[], &["run.d".to_string()], &db).unwrap();

        let path = std::env::temp_dir().join(format!("sage-parquet-ims-{}.parquet", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        let reader = SerializedFileReader::new(std::fs::File::open(&path).unwrap()).unwrap();
        let names: Vec<String> =
            reader.metadata().file_metadata().schema_descr().root_schema().get_fields().iter().map(|f| f.name().to_string()).collect();
        let at = names.iter().position(|n| n == "delta_mobility").unwrap();
        assert_eq!(&names[at + 1..at + 5], ["ccs", "ion_mobility_start", "ion_mobility_end", "ion_mobility_fwhm"]);
        let rows: Vec<_> = reader.get_row_iter(None).unwrap().map(|r| r.unwrap()).collect();
        let _ = std::fs::remove_file(&path);

        let expected = sage_core::spectrum::ccs(0.98f32 as f64, mz(2500.0, 4), 4) as f32;
        assert_eq!(rows[0].get_float(at + 1).unwrap(), expected);
        assert_eq!([rows[0].get_float(at + 2).unwrap(), rows[0].get_float(at + 3).unwrap(), rows[0].get_float(at + 4).unwrap()], [0.95, 1.01, 0.035]);
        assert!((1..=4).all(|k| rows[1].get_float(at + k).unwrap().is_nan()));
    }
}
