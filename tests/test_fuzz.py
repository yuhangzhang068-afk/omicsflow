"""Error-injection / fuzz tests for input parsers (OP 6.2).

Invariant: malformed inputs either parse cleanly or raise an OmicsFlowError subclass.
They must never raise an unexpected builtin exception or be silently mis-read
(e.g. duplicate column names that pandas would rename).
"""

import random
import tempfile
import unittest
from pathlib import Path

from omicsflow import amplicon, commercial, engine_pydeseq2, genesets, metabolomics
from omicsflow.errors import OmicsFlowError

PAYLOADS = {
    "empty": b"",
    "whitespace": b"   \n\n",
    "header_only": b"feature_id\ts1\ts2\n",
    "duplicate_header": b"feature_id\ts1\ts1\nG1\t1\t2\n",
    "unterminated_quote": b'feature_id\ts1\ts2\n"G1\t1\t2\n',
    "nul_byte": b"feature_id\ts1\ts2\nG1\t1\x002\t3\n",
    "binary": bytes(range(256)),
    "bad_utf8": b"feature_id\ts1\ts2\n\xff\xfe\t1\t2\n",
    "duplicate_ids": b"feature_id\tgene_name\ts1\ts2\nG1\tg1\t1\t2\nG1\tg2\t3\t4\n",
    "negative": b"feature_id\tgene_name\ts1\ts2\nG1\tg1\t-1\t2\n",
    "text_number": b"feature_id\tgene_name\ts1\ts2\nG1\tg1\tabc\t2\n",
    "infinite": b"feature_id\tgene_name\ts1\ts2\nG1\tg1\tinf\t2\n",
    "nan": b"feature_id\tgene_name\ts1\ts2\nG1\tg1\tNaN\t2\n",
    "ragged_row": b"feature_id\tgene_name\ts1\ts2\nG1\tg1\t1\n",
    "single_column": b"feature_id\nG1\nG2\n",
}

TSV_PARSERS = {
    "engine_counts": lambda p: engine_pydeseq2.load_counts(p),
    "engine_obs": lambda p: engine_pydeseq2.load_observations(p),
    "amplicon_counts": lambda p: amplicon.load_counts(p),
    "amplicon_obs": lambda p: amplicon.load_observations(p),
    "metabolomics_table": lambda p: metabolomics.load_metabolites(p),
    "metabolomics_obs": lambda p: metabolomics.load_observations(p),
}


def _touch(path: Path, data: bytes) -> Path:
    path.write_bytes(data)
    return path


class MalformedPayloadTest(unittest.TestCase):
    def test_tsv_parsers_only_raise_omicsflow_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, data in PAYLOADS.items():
                for suffix in (".tsv", ".csv"):
                    path = _touch(root / f"{name}{suffix}", data)
                    for parser_name, parser in TSV_PARSERS.items():
                        with self.subTest(payload=name, suffix=suffix, parser=parser_name):
                            try:
                                parser(path)
                            except OmicsFlowError:
                                pass
                            except Exception as exc:  # noqa: BLE001
                                self.fail(f"{parser_name} leaked {type(exc).__name__}: {exc}")

    def test_duplicate_header_is_rejected_not_renamed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            counts = _touch(root / "dup_counts.tsv", b"feature_id\tgene_name\ts1\ts1\nG1\tg1\t1\t2\n")
            obs = _touch(root / "dup_obs.tsv", b"sample\tgroup\tgroup\nS1\ta\tb\n")
            for parser_name, parser in TSV_PARSERS.items():
                path = obs if "obs" in parser_name else counts
                with self.subTest(parser=parser_name):
                    with self.assertRaises(OmicsFlowError) as ctx:
                        parser(path)
                    self.assertIn("重复", str(ctx.exception))

    def test_non_numeric_infinite_and_negative_counts_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("text_number", "infinite", "negative"):
                path = _touch(root / f"{name}.tsv", PAYLOADS[name])
                with self.subTest(payload=name):
                    with self.assertRaises(OmicsFlowError):
                        engine_pydeseq2.load_counts(path)
                    with self.assertRaises(OmicsFlowError):
                        metabolomics.load_metabolites(path)
                    with self.assertRaises(OmicsFlowError):
                        amplicon.load_counts(path)

    def test_yaml_json_gmt_parsers_only_raise_omicsflow_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name, data in PAYLOADS.items():
                yaml_path = _touch(root / f"{name}.yaml", data)
                json_path = _touch(root / f"{name}.json", data)
                gmt_path = _touch(root / f"{name}.gmt", data)
                for label, fn in (
                    ("contrasts", lambda: engine_pydeseq2.load_contrasts(yaml_path)),
                    ("rates", lambda: commercial.load_rates(json_path)),
                    ("gmt", lambda: genesets.describe_gene_set(gmt_path)),
                ):
                    with self.subTest(payload=name, parser=label):
                        try:
                            fn()
                        except OmicsFlowError:
                            pass
                        except Exception as exc:  # noqa: BLE001
                            self.fail(f"{label} leaked {type(exc).__name__}: {exc}")

    def test_contrasts_wrong_shapes_are_rejected(self):
        cases = [
            "contrasts: not-a-list\n",
            "contrasts:\n  - just-a-string\n",
            "contrasts:\n  - id: x\n    comparison: [a, b]\n",
            "contrasts:\n  - id: x\n    comparison: [a, b, c]\n    blocking_factors: 5\n",
            "- [unclosed\n",
            "contrasts: []\n",
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for i, text in enumerate(cases):
                path = root / f"bad{i}.yaml"
                path.write_text(text, encoding="utf-8")
                with self.subTest(case=i):
                    with self.assertRaises(OmicsFlowError):
                        engine_pydeseq2.load_contrasts(path)

    def test_random_mutations_never_raise_builtin_errors(self):
        rng = random.Random(20261216)
        valid = b"feature_id\tgene_name\ts1\ts2\ts3\nG1\tg1\t10\t20\t30\nG2\tg2\t5\t7\t9\n"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for i in range(40):
                mutated = bytearray(valid)
                for _ in range(rng.randint(1, 4)):
                    action = rng.choice(("truncate", "flip", "insert", "delete"))
                    if action == "truncate" and mutated:
                        mutated = mutated[: rng.randint(0, len(mutated) - 1)]
                    elif action == "flip" and mutated:
                        pos = rng.randrange(len(mutated))
                        mutated[pos] = rng.randrange(256)
                    elif action == "insert":
                        pos = rng.randrange(len(mutated) + 1)
                        mutated[pos:pos] = bytes([rng.randrange(256)])
                    elif action == "delete" and mutated:
                        pos = rng.randrange(len(mutated))
                        del mutated[pos]
                path = root / f"mut{i}.tsv"
                path.write_bytes(bytes(mutated))
                for parser_name, parser in TSV_PARSERS.items():
                    with self.subTest(iteration=i, parser=parser_name):
                        try:
                            parser(path)
                        except OmicsFlowError:
                            pass
                        except Exception as exc:  # noqa: BLE001
                            self.fail(f"{parser_name} leaked {type(exc).__name__} on mutation {i}: {exc}")


if __name__ == "__main__":
    unittest.main()
