import tempfile
import unittest
from pathlib import Path

from chs_atlas import (
    AtlasDatabase,
    DOMAIN_ABSENT,
    DOMAIN_NOT_ASSAYED,
    DOMAIN_PRESENT,
    DOMAIN_SPECS,
    DomainEvidence,
    annotate_class_call,
    candidate_basis,
    classify_candidate,
    compute_target_interest,
    infer_legacy_model_source,
    motor_linked_state,
    parse_output_fields,
    render_tree_figure,
    resolve_species_name,
    scan_motifs,
    specialized_flags,
    summarize_species_rows,
)


def make_domains(**states):
    domains = {}
    for domain_name, spec in DOMAIN_SPECS.items():
        domains[domain_name] = DomainEvidence(
            domain_name=domain_name,
            pfam_id=spec["pfam_id"],
            state=states.get(domain_name, DOMAIN_NOT_ASSAYED),
        )
    return domains


class CHSAtlasTests(unittest.TestCase):
    def test_species_resolution_is_case_insensitive_with_suggestions(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            db = AtlasDatabase(Path(tmpdir) / "atlas.sqlite")
            db.initialize()
            db.upsert_species("Synchytrium endobioticum")
            db.upsert_species("Chytriomyces hyalinus")
            canonical, matches = resolve_species_name(db, "synchytrium endobioticum")
            self.assertEqual(canonical, "Synchytrium endobioticum")
            self.assertEqual(matches, ["Synchytrium endobioticum"])

            missing, suggestions = resolve_species_name(db, "Synchytrium endoboticum")
            self.assertIsNone(missing)
            self.assertIn("Synchytrium endobioticum", suggestions)
            db.close()

    def test_field_aliases_support_domain_status_requests(self):
        fields = parse_output_fields("sequence_id,chs_class,division,mmd_status,dek_status", [])
        self.assertEqual(
            fields,
            [
                ("sequence_id", "sequence_id"),
                ("chs_class", "chs_class"),
                ("division", "division"),
                ("mmd_status", "mmd_status"),
                ("dek_status", "dek_status"),
            ],
        )

    def test_class_iv_requires_assayed_absence(self):
        domains = make_domains(CS2=DOMAIN_PRESENT, **{"Cyt-b5": DOMAIN_PRESENT}, MMD=DOMAIN_ABSENT, DEK=DOMAIN_ABSENT)
        chs_class, explanation = classify_candidate(domains, is_candidate=True)
        self.assertEqual(chs_class, "IV")
        self.assertIn("assayed ABSENT", explanation)

        not_assayed_domains = make_domains(
            CS2=DOMAIN_PRESENT,
            **{"Cyt-b5": DOMAIN_PRESENT},
            MMD=DOMAIN_NOT_ASSAYED,
            DEK=DOMAIN_NOT_ASSAYED,
        )
        chs_class, explanation = classify_candidate(not_assayed_domains, is_candidate=True)
        self.assertEqual(chs_class, "Unclassified")
        self.assertIn("do not satisfy", explanation)

    def test_motif_scanning_coordinates(self):
        sequence = "M" * 40 + "QAAEY" + "M" * 30 + "EDRKL" + "M" * 20 + "QARRW" + "M" * 10
        motifs = scan_motifs(sequence)
        self.assertTrue(motifs["QXXEY"].present)
        self.assertEqual(motifs["QXXEY"].coordinate, 41)
        self.assertTrue(motifs["EDRXL"].present)
        self.assertEqual(motifs["EDRXL"].coordinate, 76)
        self.assertTrue(motifs["QXRRW"].present)
        self.assertEqual(motifs["QXRRW"].coordinate, 101)

    def test_candidate_basis_uses_motif_screen_when_cs2_not_assayed(self):
        motifs = scan_motifs("M" * 100 + "QAAEY" + "M" * 100 + "EDRKL" + "M" * 600)
        domains = make_domains()
        is_candidate, basis = candidate_basis("M" * 100 + "QAAEY" + "M" * 100 + "EDRKL" + "M" * 600, motifs, domains, 700)
        self.assertTrue(is_candidate)
        self.assertTrue(basis.startswith("motif_screen"))

    def test_motor_linked_state_withholds_when_dek_not_assayed(self):
        domains = make_domains(CS2=DOMAIN_PRESENT, MMD=DOMAIN_PRESENT, DEK=DOMAIN_NOT_ASSAYED)
        self.assertEqual(motor_linked_state(domains), DOMAIN_NOT_ASSAYED)

        domains = make_domains(CS2=DOMAIN_PRESENT, MMD=DOMAIN_PRESENT, DEK=DOMAIN_PRESENT)
        self.assertEqual(motor_linked_state(domains), DOMAIN_PRESENT)

    def test_specialized_flags_capture_class_iv_like_unresolved_cases(self):
        domains = make_domains(CS2=DOMAIN_PRESENT, **{"Cyt-b5": DOMAIN_PRESENT}, MMD=DOMAIN_ABSENT, DEK=DOMAIN_ABSENT)
        flags = specialized_flags(domains, "IV")
        self.assertTrue(flags["cytb5_positive"])
        self.assertTrue(flags["cs2_core_positive"])
        self.assertTrue(flags["likely_class_iv"])
        self.assertFalse(flags["unresolved_but_specialized"])

        unresolved = make_domains(CS2=DOMAIN_PRESENT, **{"Cyt-b5": DOMAIN_PRESENT}, MMD=DOMAIN_PRESENT, DEK=DOMAIN_NOT_ASSAYED)
        unresolved_flags = specialized_flags(unresolved, "Unclassified")
        self.assertTrue(unresolved_flags["mmd_positive"])
        self.assertTrue(unresolved_flags["unresolved_but_specialized"])

    def test_i_ii_iii_calls_are_marked_provisional_when_cs1_not_assayed(self):
        domains = make_domains(CS2=DOMAIN_PRESENT, CS1N=DOMAIN_PRESENT, CS1=DOMAIN_NOT_ASSAYED)
        chs_class, explanation = classify_candidate(domains, is_candidate=True)
        self.assertEqual(chs_class, "I/II/III")
        metadata = annotate_class_call(domains, True, chs_class, explanation)
        self.assertEqual(metadata.confidence, "provisional")
        self.assertIn("PF01644/CS1 was not assayed", metadata.note)

    def test_i_ii_iii_calls_remain_provisional_when_cs1n_is_present_but_cs1_is_absent(self):
        domains = make_domains(CS2=DOMAIN_PRESENT, CS1N=DOMAIN_PRESENT, CS1=DOMAIN_ABSENT)
        chs_class, explanation = classify_candidate(domains, is_candidate=True)
        self.assertEqual(chs_class, "I/II/III")
        metadata = annotate_class_call(domains, True, chs_class, explanation)
        self.assertEqual(metadata.confidence, "provisional")
        self.assertIn("did not recover PF01644/CS1", metadata.note)

    def test_target_interest_penalizes_unresolved_candidates(self):
        sequence = "M" * 40 + "QAAEY" + "M" * 30 + "EDRKL" + "M" * 20 + "QARRW" + "M" * 10
        motifs = scan_motifs(sequence)
        supported = make_domains(CS2=DOMAIN_PRESENT, MMD=DOMAIN_PRESENT, DEK=DOMAIN_PRESENT, **{"Cyt-b5": DOMAIN_PRESENT})
        supported_class, supported_explanation = classify_candidate(supported, True)
        supported_meta = annotate_class_call(supported, True, supported_class, supported_explanation)
        supported_score = compute_target_interest(
            supported,
            motifs,
            supported_class,
            DOMAIN_PRESENT,
            "motif_supported",
            supported_meta,
        )

        unresolved = make_domains(CS2=DOMAIN_PRESENT)
        unresolved_class, unresolved_explanation = classify_candidate(unresolved, True)
        unresolved_meta = annotate_class_call(unresolved, True, unresolved_class, unresolved_explanation)
        unresolved_score = compute_target_interest(
            unresolved,
            motifs,
            unresolved_class,
            DOMAIN_ABSENT,
            "absent",
            unresolved_meta,
        )
        self.assertGreater(supported_score.score, unresolved_score.score)
        self.assertIn("unresolved_penalty", unresolved_score.basis)

    def test_legacy_model_source_keeps_not_assayed_distinct_from_missing(self):
        self.assertEqual(infer_legacy_model_source(DOMAIN_NOT_ASSAYED, None), "MISSING")
        self.assertEqual(infer_legacy_model_source(DOMAIN_NOT_ASSAYED, "/tmp/cs2_chytrid.hmm"), "NOT_ASSAYED")
        self.assertEqual(infer_legacy_model_source(DOMAIN_PRESENT, "/tmp/cs2_chytrid.hmm"), "LOCAL_CHYTRID_PROFILE")

    def test_species_summary_surfaces_local_custom_cs1_note(self):
        rows = [
            {
                "species": "Synchytrium endobioticum",
                "sequence_id": "TPX1",
                "chs_class": "I/II/III",
                "target_interest_score": 80,
                "motor_linked_candidate": 0,
                "cytb5_positive": 0,
                "dek_positive": 0,
                "unresolved_but_specialized": 0,
                "class_call_confidence": "supported",
                "domain_architecture": "CS1N + CS1 + CS2",
                "motor_domain_functional_signature": "absent",
                "CS1_model_source": "LOCAL_CUSTOM",
            },
            {
                "species": "Synchytrium endobioticum",
                "sequence_id": "TPX2",
                "chs_class": "VI",
                "target_interest_score": 55,
                "motor_linked_candidate": 0,
                "cytb5_positive": 0,
                "dek_positive": 0,
                "unresolved_but_specialized": 0,
                "class_call_confidence": "supported",
                "domain_architecture": "CS2",
                "motor_domain_functional_signature": "absent",
                "CS1_model_source": "LOCAL_CUSTOM",
            },
        ]
        summary = summarize_species_rows(rows, top_n=5)
        self.assertEqual(summary["species_summary"][1]["value"], 2)
        self.assertTrue(any("LOCAL_CUSTOM" in note for note in summary["notes"]))

    def test_tree_renderer_explicitly_reports_species_absence(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            tree_path = root / "vi_cs2.fasttree.nwk"
            tip_metadata = root / "vi_cs2.tip_metadata.tsv"
            out_path = root / "vi_cs2.png"
            tree_path.write_text("(A:0.1,B:0.2);\n", encoding="utf-8")
            tip_metadata.write_text(
                "\n".join(
                    [
                        "sequence_id\tspecies\tchs_class\tdomain_architecture\ttarget_interest_score\tclass_call_confidence\tmotor_linked_candidate\tmmd_positive\tcytb5_positive\tdek_positive\tcs2_start\tcs2_end\tcs2_length",
                        "A\tChytriomyces hyalinus\tVI\tCS2\t10\tsupported\t0\t0\t0\t0\t1\t100\t100",
                        "B\tBatrachochytrium dendrobatidis\tVI\tCS2\t10\tsupported\t0\t0\t0\t0\t1\t100\t100",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            result = render_tree_figure(
                tree_path=tree_path,
                tip_metadata_path=tip_metadata,
                out_path=out_path,
                chs_class="VI",
                division="3",
                highlight_species="Synchytrium endobioticum",
            )
            self.assertEqual(result["species_tip_count"], 0)
            self.assertIn("absent from this partition", result["note"])
            self.assertTrue(out_path.exists())


if __name__ == "__main__":
    unittest.main()
