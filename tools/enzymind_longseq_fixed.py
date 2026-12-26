"""Match independent new fixed-pool results with P2 only after inference."""

import math
import os
from collections import Counter

from tools.enzymind_longseq_baseline import OUT


def fixed(out, models=None):
    os.environ["ENZYME_MINER_EXCLUDE_AF3"] = "1"
    from tools.run_enzymind_p2 import fixed_inputs, verify_repeat
    from enzyme_miner.enzymind_p2 import P2, MODELS, config_profiles, predict_p2, read, write_json

    profiles = config_profiles()
    profiles["UniKP"]["compare_windows"] = True
    profiles["DEKP"]["coordinate_roots"] = [str(out / "inputs"), str(P2 / "p2_v1/structures/raw")]
    groups = list(fixed_inputs())
    failures = []
    for name in models or MODELS:
        for case, mining, ids in groups:
            location = out / "A" / "fixed" / case / (name + ".json")

            def predict(ids):
                return predict_p2(mining, ids, mining["reaction"], profiles, out / "A", models=[name])[name]

            first = predict(ids)
            complete = [k for k, v in first.items() if v["status"] == "ok"]
            repeat = predict(complete[::-1]) if complete else {}
            verify_repeat(first, repeat)
            old = read(P2 / "p2_v1" / "fixed" / case / (name + ".json"))["predictions"]
            for key, value in list(first.items()):
                if value["source"] == "exact_cache":
                    value = first[key] = read(out / "A/cache" / name / (value["prediction_key"] + ".json"))
                prior = old[key]
                if value["status"] not in ("ok", "structure_missing"):
                    print(name, case, value["reason"], flush=True)
                    failures.append((case, name, key))
                    continue
                if value["original_length"] > 1000 or prior["status"] != "ok":
                    continue
                if value["status"] != "ok" or any(
                    value.get(k) != prior.get(k)
                    for k in (
                        "version",
                        "substrate_smiles",
                        "reaction",
                        "chain",
                        "structure_sha256",
                        "sequence_id",
                    )
                ):
                    failures.append((case, name, "incomparable"))
                    continue
                value["raw_abs"] = abs(value["raw"] - prior["raw"])
                value["physical_abs"] = abs(value["kcat"] - prior["kcat"])
                if value["raw_abs"] > 1.0e-6 or not math.isclose(
                    value["kcat"], prior["kcat"], abs_tol=1.0e-8, rel_tol=3.0e-6
                ):
                    failures.append((case, name, "numeric_drift"))
            write_json(location, dict(predictions=first, repeat=repeat))
            print(name, case, Counter(v["status"] for v in first.values()), len(repeat), "hits", flush=True)
            if not complete and any(v["status"] == "execution_error" for v in first.values()):
                break
    return failures


if __name__ == "__main__":
    import sys

    errors = fixed(OUT, sys.argv[1:])
    if errors:
        raise SystemExit(str(errors[:4]))
