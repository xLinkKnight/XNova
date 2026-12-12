//! The Quantification tab's isobaric sections (sage-gui): the label type and
//! where its reporters are read, then TMT-Integrator's options as FragPipe
//! 24's Quant (Isobaric) tab has them, the plexes' channels and the crosslink
//! levels. The settings are `crate::isobaric`'s.

use super::*;

/// The isobaric sections of the Quantification tab
pub(crate) fn isobaric_sections(ui: &mut Ui, s: &mut Settings) {
    use crate::isobaric::{GroupBy, NormChoice, Preset};
    use sage_core::tmt::QuantLevel;
    use sage_core::tmt_integrator::{Aggregation, Analysis, Reference};
    heading(ui, "Isobaric labels (TMT, iTRAQ, DiLeu)");
    grid(ui, "quant_tmt", |ui| {
        row(ui, "Label type", "The isobaric labelling kit (FragPipe's label types). Reporter ions are read into \
            tmt.tsv, one row per scan (crosslink searches: columns tmt_1 … of crosslinks.sage.tsv), and with \
            TMT-Integrator below into its reports. Reporter m/z come from the reagents' isotope compositions: TMT and \
            TMTpro as Thermo Fisher lists them, TMT-35's deuterated channels 2.9 mDa above their partners, iTRAQ and \
            DiLeu from their reporters' formulas. sCLIP-6, IBT-16, DeAla-13 and Trp-2 have no masses built in: give \
            them below, as for custom masses.\n\
            Add the label's modifications on the Modifications tab: Fixed on the peptide N-terminus (^). On K: Fixed \
            for linear searches, but Variable for crosslink searches, since a crosslinked lysine carries no label and \
            a fixed label would block every lysine link.",
            |ui| {
                ComboBox::from_id_salt("tmt")
                    .selected_text(s.tmt.label())
                    .width(160.0)
                    .show_ui(ui, |ui| {
                        for t in Tmt::ALL {
                            ui.selectable_value(&mut s.tmt, t, t.label());
                        }
                    })
                    .response
            });
        if s.tmt == Tmt::None {
            return;
        }
        if s.labels.enabled {
            row(ui, "Hyperplexing", "SILAC (or dimethyl) labels on top of the isobaric ones (MS1 quantification, \
                Mode labeling): each MS1 label gets the plex's channels as sub-plexes of its own, which only its \
                PSMs fill (a light PSM's reporters are the light samples', a heavy one's the heavy samples'), as \
                TMT-Integrator's light_subplex and heavy_subplex do. The reports get a column per channel and label \
                (<sample>_<label>); a peptide's light and heavy forms are one entry. With Normalization None and the \
                MS1 reference intensities, the light and heavy abundances of a channel add up to its sample, so \
                their share follows the labelling (e.g. protein turnover in dynamic SILAC).",
                |ui| ui.label("each SILAC label gets the plex's channels"));
        }
        if !s.tmt.has_masses() {
            let names = s.tmt.channels(&s.iso.reporter_mz);
            let hint = if s.tmt == Tmt::Custom {
                "m/z of each channel, separated by commas".to_string()
            } else {
                format!("{} m/z: {}", names.len(), names.join(", "))
            };
            row(ui, "Reporter m/z", "The reporter ions' m/z, one per channel in the label type's order, separated by \
                commas (custom masses: as many channels as m/z).",
                |ui| {
                    let mut text = s.iso.reporter_mz.iter().map(|m| format!("{m}")).collect::<Vec<_>>().join(", ");
                    let r = ui.add(egui::TextEdit::singleline(&mut text).hint_text(hint).desired_width(360.0));
                    if r.changed() {
                        s.iso.reporter_mz = text.split([',', ';', ' ']).filter_map(|x| x.trim().parse().ok()).collect();
                    }
                    let want = if s.tmt == Tmt::Custom { s.iso.reporter_mz.len().max(1) } else { names.len() };
                    if s.iso.reporter_mz.len() != want {
                        ui.label(RichText::new(format!("{} of {want}", s.iso.reporter_mz.len())).color(theme::status_of(ui).bad));
                    }
                    r
                });
        }
        row(ui, "Quant level", "Where the reporter ions are read:\n\
            • MS2: the identification's MS2 scan\n\
            • MS3: its SPS-MS3 scan (default, as XNova 2.6 and earlier)\n\
            • ZOOM-HR: the high-resolution quantification scan the Orbitrap Astral Zoom's TMT HR mode takes of the same \
            precursor (the scan of the pair with the narrower m/z range). Untested: no public data yet.\n\
            Reporters are read from every centroid of the scan, before the search keeps its most intense peaks.",
            |ui| {
                let a = ui.radio_value(&mut s.tmt_level, QuantLevel::Ms2, "MS2");
                let b = ui.radio_value(&mut s.tmt_level, QuantLevel::Ms3, "MS3");
                a | b | ui.radio_value(&mut s.tmt_level, QuantLevel::ZoomHr, "ZOOM-HR")
            });
        row(ui, "Mass tolerance", "Reporter ion tolerance: the most intense peak within it is taken. Default 20 ppm \
            (FragPipe's; 10 in its Astral workflow).",
            |ui| theme::number(ui, &mut s.iso.tolerance, 1.0..=100.0, 1.0, |d| d.suffix(" ppm").max_decimals(1)));
        row(ui, "Signal-to-noise", "Reporter signal-to-noise instead of intensity: Thermo .raw files read directly \
            take each reporter's noise from the file's centroid data (as do TMT-Integrator's min resolution and min \
            SNR); mzML files need noise arrays (ThermoRawFileParser -N).",
            |ui| ui.checkbox(&mut s.tmt_sn, "use S/N"));
        row(ui, "TMT-Integrator", "Integrate the reporter ions into reports at the gene, protein, peptide and site \
            levels with TMT-Integrator's seven steps (Chang et al., Nat Commun 2026): PSM filters, ratios to a \
            reference, grouping, outlier removal, aggregation, normalization and abundances. Reports go to \
            tmt-report/ with FragPipe's file names and columns (ratio_<level>_<normalization>.tsv, \
            abundance_<level>_<normalization>.tsv, experiment_annotation.tsv), with tmt_psms.tsv listing every PSM \
            and what the filters made of it. Off: tmt.tsv only.",
            |ui| ui.checkbox(&mut s.iso.integrator, "reports in tmt-report/"));
    });
    if s.tmt == Tmt::None || !s.iso.integrator {
        return;
    }
    grid(ui, "quant_tmt_basic", |ui| {
        row(ui, "Presets", "FragPipe 24's TMT workflows: label type, quant level and TMT-Integrator's settings \
            (TMT10, TMT10-MS3, TMT10-bridge, TMT10-phospho, TMT16, TMT16-MS3, TMT18-Astral, TMT35, iTRAQ4). Defaults: \
            sage.exe's, FragPipe's TMT10 workflow values. Neither changes the plexes' channels.",
            |ui| {
                let mut picked = None;
                let combo = ComboBox::from_id_salt("tmt_preset").selected_text("workflow…").width(140.0).show_ui(ui, |ui| {
                    for p in Preset::ALL {
                        if ui.selectable_label(false, p.label()).clicked() {
                            picked = Some(p);
                        }
                    }
                });
                if let Some(p) = picked {
                    let (label, level, new) = p.apply(&s.iso);
                    s.iso = new;
                    s.tmt = label;
                    s.tmt_level = level;
                }
                let b = ui.button("Defaults");
                if b.clicked() {
                    let plexes = std::mem::take(&mut s.iso.plexes);
                    s.iso = crate::isobaric::IsoSettings { plexes, ..Default::default() };
                }
                combo.response | b
            });
        let iso = &mut s.iso;
        row(ui, "Define reference", "What each PSM's ratios are taken to (TMT-Integrator's step 2):\n\
            • reference sample: one channel of each plex, the sample whose name holds the ref sample tag (a pooled \
            bridge sample)\n\
            • virtual (default, FragPipe's workflows): the mean of the PSM's channels above 0\n\
            • virtual sum, virtual median: their sum, their median (TMT-Integrator's config-only choices)\n\
            • none: no ratios, the reporter intensities themselves are aggregated (TMT-Integrator's raw abundance, \
            add_Ref -2; Analysis type abundance)\n\
            TMT-35's deuterated and non-deuterated channels are two sub-plexes, each with its own reference.",
            |ui| {
                ComboBox::from_id_salt("tmt_reference")
                    .selected_text(reference_label(iso.reference))
                    .width(200.0)
                    .show_ui(ui, |ui| {
                        for r in [Reference::Sample, Reference::Average, Reference::Sum, Reference::Median, Reference::None] {
                            ui.selectable_value(&mut iso.reference, r, reference_label(r));
                        }
                        // no reference: the intensities themselves
                        if iso.reference == Reference::None {
                            iso.analysis = Analysis::Abundance;
                        }
                    })
                    .response
            });
        if iso.reference == Reference::Sample {
            row(ui, "Ref sample tag", "Part of the reference sample's name, found in exactly one channel of each plex. \
                Default Bridge.",
                |ui| ui.add(egui::TextEdit::singleline(&mut iso.ref_tag).desired_width(120.0)));
            row(ui, "Ref D sample tag (TMT-35)", "The same for TMT-35's deuterated sub-plex. Default Pool.",
                |ui| ui.add(egui::TextEdit::singleline(&mut iso.ref_d_tag).desired_width(120.0)));
        }
        row(ui, "Group by", "The levels reports are written at (step 3): all (default; gene, protein, peptide and \
            modified peptide, with a mod tag also multi-site and single-site), or one. Genes come from the FASTA \
            headers (GN=); a protein without one counts under its accession.",
            |ui| {
                ComboBox::from_id_salt("tmt_group_by")
                    .selected_text(iso.group_by.label())
                    .width(200.0)
                    .show_ui(ui, |ui| {
                        for g in GroupBy::ALL {
                            ui.selectable_value(&mut iso.group_by, g, g.label());
                        }
                    })
                    .response
            });
        row(ui, "Normalization", "Step 6, at each level:\n\
            • None\n\
            • MD (default): each sample's median ratio taken off\n\
            • GN: MD, then each sample scaled to the median MAD of all\n\
            • SL+IRS: sample loading, then internal reference scaling (Plubell et al. 2017), on abundances; an \
            abundance report only\n\
            • All: None, MD and GN, a report each",
            |ui| {
                ComboBox::from_id_salt("tmt_norm")
                    .selected_text(iso.normalization.label())
                    .width(260.0)
                    .show_ui(ui, |ui| {
                        for n in NormChoice::ALL {
                            ui.selectable_value(&mut iso.normalization, n, n.label());
                        }
                    })
                    .response
            });
        row(ui, "Log2 transform", "Ratios and abundances on the log2 scale (default on).",
            |ui| ui.checkbox(&mut iso.log2, "log2 transform the intensity"));
        row(ui, "MSstatsTMT", "Also write tmt-report/msstats_tmt.csv: the PSMs step 1 kept, each channel's \
            reporter intensity, in MSstatsTMT's input format (ProteinName, PeptideSequence, Charge, PSM, Mixture, \
            TechRepMixture, Run, Fraction, Channel, Condition, BioReplicate, Intensity). A reference sample is its \
            condition Norm.",
            |ui| ui.checkbox(&mut iso.msstats, "write msstats_tmt.csv"));
    });

    heading(ui, "Plexes and channels");
    tmt_plexes(ui, s);
    let iso = &mut s.iso;

    heading(ui, "PTM reports");
    grid(ui, "quant_tmt_ptm", |ui| {
        row(ui, "Mod tag", "The modification of PTM reports, as residue(mass) separated by commas: \
            S(79.9663),T(79.9663),Y(79.9663) for phospho, K(114.0429) for ubiquitin; none (default) for global \
            reports. With a tag, only PSMs carrying it count, and the multi-site and single-site reports are added.",
            |ui| ui.add(egui::TextEdit::singleline(&mut iso.mod_tag).desired_width(260.0)));
        row(ui, "Min site probability", "A site is localized at this localization probability or more (Site \
            localization, Scoring & output tab): -1 global reports (default); 0 sites as the search placed them; above \
            0 (e.g. 0.75) XNova's localization probability. Multi-site and single-site reports are untested on \
            data.",
            |ui| theme::number(ui, &mut iso.min_site_probability, -1.0..=1.0, 0.05, |d| d.max_decimals(2)));
    });

    heading(ui, "Filtering and aggregation");
    grid(ui, "quant_tmt_filters", |ui| {
        row(ui, "Peptide-gene uniqueness", "Step 1:\n\
            • keep all PSMs (default)\n\
            • no PSMs mapping to multiple genes in the dataset (another gene the PSMs show)\n\
            • no PSMs mapping to multiple genes in the FASTA",
            |ui| {
                let labels = ["keep all PSMs", "not shared with genes in the data", "not shared with genes in the FASTA"];
                ComboBox::from_id_salt("tmt_unique_gene")
                    .selected_text(labels[iso.unique_gene.min(2) as usize])
                    .width(260.0)
                    .show_ui(ui, |ui| {
                        for (i, l) in labels.iter().enumerate() {
                            ui.selectable_value(&mut iso.unique_gene, i as u8, *l);
                        }
                    })
                    .response
            });
        row(ui, "Peptide-protein uniqueness", "Step 1: unique+razor (default; a shared peptide counts for the protein \
            group with the most peptides) or unique only.",
            |ui| {
                let a = ui.radio_value(&mut iso.unique_peptides, false, "unique+razor");
                a | ui.radio_value(&mut iso.unique_peptides, true, "unique only")
            });
        row(ui, "Min PSM probability", "Step 1: PSMs below this probability (1 - posterior error probability; \
            crosslinks: 1 - their q-value) are left out, on top of the 1% FDR. Default 0.9.",
            |ui| theme::number(ui, &mut iso.min_probability, 0.0..=1.0, 0.05, |d| d.max_decimals(3)));
        row(ui, "Min purity", "Step 1: the precursor's share of the MS1 intensity in its isolation window (the MS1 \
            scan before the MS2 scan, at its compensation voltage on a FAIMS run; its isotopes within 10 ppm). PSMs \
            below are left out. Default 0.5. Not computed for timsTOF runs, whose PSMs are kept.",
            |ui| theme::number(ui, &mut iso.min_purity, 0.0..=1.0, 0.05, |d| d.max_decimals(3)));
        row(ui, "Min intensity (percent)", "Step 1: the share of each plex's PSMs with the lowest summed reporter \
            intensity left out. Default 0.05 (5%; FragPipe's phospho workflows 0.025).",
            |ui| theme::number(ui, &mut iso.min_percent, 0.0..=1.0, 0.01, |d| d.max_decimals(3)));
        row(ui, "Min resolution", "Step 1, Thermo .raw files: a PSM is left out if a channel with S/N 1 or more \
            has a lower resolution. Default 0 (FragPipe's Astral workflow 45,000).",
            |ui| theme::number(ui, &mut iso.min_resolution, 0.0..=1_000_000.0, 1000.0, |d| d.max_decimals(0)));
        row(ui, "Min SNR", "Step 1, Thermo .raw files: a PSM is left out if its channels' summed S/N is lower. \
            Default 0 (FragPipe's Astral workflow 1,000).",
            |ui| theme::number(ui, &mut iso.min_snr, 0.0..=1_000_000.0, 100.0, |d| d.max_decimals(0)));
        row(ui, "Min best peptide probability", "A report lists an entry only if its best PSM's probability reaches \
            this. Default 0.9 (FragPipe's workflows; its tab shows 0).",
            |ui| theme::number(ui, &mut iso.min_best_probability, 0.0..=1.0, 0.05, |d| d.max_decimals(2)));
        row(ui, "Min NTT", "Step 1: the enzymatic termini a peptide needs (2 for a fully enzymatic one, 1 for a \
            semi-enzymatic one). Default 0.",
            |ui| num(ui, &mut iso.min_ntt, 0..=2, 1.0));
        row(ui, "Aggregation method", "Step 5: each group's ratio per channel is the median of its PSMs' (default), \
            or their median weighted by precursor intensity (better for large fold changes in MS2 data, Chang et al. \
            2026).",
            |ui| {
                let a = ui.radio_value(&mut iso.aggregation, Aggregation::Median, "median");
                a | ui.radio_value(&mut iso.aggregation, Aggregation::Weighted, "weighted")
            });
        row(ui, "Best PSM", "Step 1: of the PSMs of one peptide ion (sequence, charge and mass) in one run, only the \
            one with the highest summed reporter intensity counts (default on).",
            |ui| ui.checkbox(&mut iso.best_psm, "best PSM"));
        row(ui, "PSM norm", "Step 2: each channel's ratios normalized by retention time, in 10 bins per plex \
            (default off).",
            |ui| ui.checkbox(&mut iso.psm_norm, "PSM norm"));
        row(ui, "Allow overlabel", "Step 1: keep PSMs labelled on S (when the search allowed it; default on).",
            |ui| ui.checkbox(&mut iso.allow_overlabel, "allow overlabel"));
        row(ui, "Allow unlabeled", "Step 1: keep PSMs without the label (default off). DiLeu, DeAla and custom \
            masses have no tag mass to check: every PSM counts as labelled.",
            |ui| ui.checkbox(&mut iso.allow_unlabeled, "allow unlabeled"));
        row(ui, "Outlier removal", "Step 4: per group, plex and channel, ratios outside Q1 - 1.5 IQR and \
            Q3 + 1.5 IQR left out (groups of 4 PSMs or more; default on).",
            |ui| ui.checkbox(&mut iso.outlier_removal, "outlier removal"));
        row(ui, "Exclude proteins", "Step 1: PSMs of proteins whose accession holds one of these, separated by \
            commas (e.g. sp|,tr|); none (default). Contaminants (contam_) are always left out.",
            |ui| ui.add(egui::TextEdit::singleline(&mut iso.exclude_proteins).desired_width(200.0)));
    });

    heading(ui, "Ratio to abundance");
    grid(ui, "quant_tmt_abundance", |ui| {
        row(ui, "Reference intensity", "Step 7: abundance = ratio + log2 of each entry's reference intensity, the \
            mean over plexes of the summed intensity of its 3 most intense PSMs, each:\n\
            • MS1 (default): its precursor's MS1 peak (its ion's own peak in its run), weighted by the reference's \
            share of the reporter intensity\n\
            • MS2: the reference's reporter intensity",
            |ui| {
                let a = ui.radio_value(&mut iso.ms1_intensity, true, "MS1");
                a | ui.radio_value(&mut iso.ms1_intensity, false, "MS2")
            });
        row(ui, "Print reference intensity", "Add each plex's reference intensity (RefInt_<plex>) to the reports.",
            |ui| ui.checkbox(&mut iso.print_ref_intensity, "print reference intensity"));
        row(ui, "Analysis type", "TMT-Integrator's config-only abn_type: ratio (default) takes every PSM's ratios to \
            the reference; abundance aggregates the reporter intensities themselves (no ratios; normalization None or \
            SL+IRS; raw2abundance_ reports).",
            |ui| {
                let a = ui.radio_value(&mut iso.analysis, Analysis::Ratio, "ratio");
                a | ui.radio_value(&mut iso.analysis, Analysis::Abundance, "abundance")
            });
    });

    if s.crosslink.enabled {
        let iso = &mut s.iso;
        heading(ui, "Isobaric crosslinks");
        grid(ui, "quant_tmt_crosslinks", |ui| {
            row(ui, "Crosslink levels", "Reports of the crosslinks (their CSMs at 1% CSM and crosslink FDR, through the \
                same steps): per crosslinked species (the peptide pair with its modifications), per residue pair (a \
                unique crosslink) and per protein pair (abundance_crosslink-species_MD.tsv, \
                abundance_crosslink-residue-pair_MD.tsv, abundance_crosslink-protein-pair_MD.tsv).",
                |ui| {
                    let a = ui.checkbox(&mut iso.crosslink_levels[0], "species");
                    let b = ui.checkbox(&mut iso.crosslink_levels[1], "residue pairs");
                    a | b | ui.checkbox(&mut iso.crosslink_levels[2], "protein pairs")
                });
            row(ui, "Normalize with linear peptides", "MD and GN take each channel's median (and MAD) from the linear \
                search's proteins of the same plexes when it quantified 100 or more (crosslinks are few); otherwise \
                the crosslinks' own.",
                |ui| ui.checkbox(&mut iso.crosslink_linear_normalization, "normalize with the linear proteins"));
        });
    }
}

fn reference_label(r: sage_core::tmt_integrator::Reference) -> &'static str {
    use sage_core::tmt_integrator::Reference;
    match r {
        Reference::Sample => "reference sample",
        Reference::Average => "virtual (average)",
        Reference::Sum => "virtual (sum)",
        Reference::Median => "virtual (median)",
        Reference::None => "none (raw abundance)",
    }
}

/// The plexes: each run's plex (the experiment design's experiment) and each
/// plex's channels, with FragPipe's annotation files importable
fn tmt_plexes(ui: &mut Ui, s: &mut Settings) {
    let files: Vec<String> = s.spectra.iter().map(|p| p.rsplit(['/', '\\']).next().unwrap_or(p).to_string()).collect();
    let channels = s.tmt.channels(&s.iso.reporter_mz);
    // the plexes in order of their first run; without a design, one
    let mut plexes: Vec<String> = Vec::new();
    for f in &files {
        if let Some((_, e, _)) = s.ms1.experiments.iter().find(|(file, e, _)| file == f && !e.trim().is_empty()) {
            if !plexes.contains(&e.trim().to_string()) {
                plexes.push(e.trim().to_string());
            }
        }
    }
    let unassigned = files.iter().any(|f| !s.ms1.experiments.iter().any(|(file, e, _)| file == f && !e.trim().is_empty()));
    if plexes.is_empty() {
        plexes.push("plex1".into());
    }
    grid(ui, "quant_tmt_plexes", |ui| {
        row(ui, "Runs", "Each run's plex: the runs (fractions) of one plex share its name, as FragPipe's experiments. \
            With no plex set, all runs are one plex, plex1; once one is set, a run left empty is a plex of its own, \
            named by its file. This is the experiment design of label-free quantification.",
            |ui| {
                ui.vertical(|ui| {
                    if files.is_empty() {
                        ui.label("Add spectrum files on the Files tab.");
                    }
                    egui::Grid::new("tmt_design_rows").striped(true).show(ui, |ui| {
                        for name in &files {
                            let at = s.ms1.experiments.iter().position(|(f, _, _)| f == name);
                            let mut plex = at.map_or(String::new(), |i| s.ms1.experiments[i].1.clone());
                            ui.label(name);
                            let e = ui.add(egui::TextEdit::singleline(&mut plex).hint_text("plex1").desired_width(140.0));
                            if e.changed() {
                                let replicate = at.and_then(|i| s.ms1.experiments[i].2);
                                match at {
                                    Some(i) => s.ms1.experiments[i] = (name.clone(), plex.clone(), replicate),
                                    None => s.ms1.experiments.push((name.clone(), plex.clone(), None)),
                                }
                            }
                            ui.end_row();
                        }
                    });
                })
                .response
            });
    });
    if unassigned && plexes.len() > 1 {
        note(ui, "Some runs have no plex: each is a plex of its own, named by its file.");
    }
    for plex in plexes {
        let mut rows = s.iso.channels_of(&plex, &channels);
        let mut changed = false;
        egui::CollapsingHeader::new(format!("Channels of {plex}"))
            .id_salt(("tmt_channels", plex.as_str()))
            .default_open(false)
            .show(ui, |ui| {
                note(ui, "Each channel's sample (NA: the channel is not used), and for MSstatsTMT and FragPipe-Analyst its \
                    condition and replicate (empty: from a sample name like HEK_3). Sample names are the reports' columns.");
                ui.horizontal(|ui| {
                    if ui.button("Import FragPipe annotation…").on_hover_text("A FragPipe annotation file \
                        (<experiment>_annotation.txt): one line per channel, its name and its sample").clicked()
                    {
                        if let Some(path) = rfd::FileDialog::new().add_filter("Annotation", &["txt", "tsv"]).pick_file() {
                            match std::fs::read_to_string(&path).map_err(|e| e.to_string()).and_then(|t| crate::isobaric::parse_annotation(&t)) {
                                Ok(found) => {
                                    for a in found {
                                        if let Some(r) = rows.iter_mut().find(|r| r.channel == a.channel) {
                                            *r = a;
                                        }
                                    }
                                    changed = true;
                                }
                                Err(e) => {
                                    rfd::MessageDialog::new()
                                        .set_title("Annotation file")
                                        .set_description(format!("{}: {e}", path.display()))
                                        .set_level(rfd::MessageLevel::Warning)
                                        .show();
                                }
                            }
                        }
                    }
                    if ui.button("Defaults").on_hover_text("Samples <plex>_<channel>").clicked() {
                        rows = channels
                            .iter()
                            .map(|c| crate::isobaric::ChannelAnnotation { channel: c.clone(), sample: format!("{plex}_{c}"), ..Default::default() })
                            .collect();
                        changed = true;
                    }
                });
                egui::Grid::new(("tmt_channel_rows", plex.as_str())).striped(true).show(ui, |ui| {
                    ui.label(theme::bold("Channel"));
                    ui.label(theme::bold("Sample"));
                    ui.label(theme::bold("Condition"));
                    ui.label(theme::bold("Replicate"));
                    ui.end_row();
                    for r in rows.iter_mut() {
                        ui.label(&r.channel);
                        changed |= ui.add(egui::TextEdit::singleline(&mut r.sample).desired_width(160.0)).changed();
                        changed |= ui.add(egui::TextEdit::singleline(&mut r.condition).desired_width(110.0)).changed();
                        changed |= ui.add(egui::TextEdit::singleline(&mut r.replicate).desired_width(70.0)).changed();
                        ui.end_row();
                    }
                });
            });
        if changed {
            s.iso.set_channels(&plex, rows);
        }
    }
}

