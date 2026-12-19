"""Computable measure from FHIR R4: the reference surrogate (Phenotypic Age) computed only from
FHIR Patient + LOINC-coded lab Observation resources, each lab written in either SI or US conventional
units (UCUM), then checked against the Python reference on the same NHANES hold-out participants.

Step 1 writes one FHIR R4 Bundle per participant (NHANES 2005-2010 hold-out, cycles 4-6) to
data/fhir_holdout.ndjson. Each Observation's unit is drawn at random (seed 20261218) between SI and the
US conventional unit an EHR reports, as happens across health systems.
Step 2 (measure_from_bundle) reads ONLY the bundle: LOINC code -> analyte, UCUM unit -> SI factor,
age from Patient.birthDate and Observation.effectiveDateTime. It never sees the data frame.
Step 3 compares per-patient scores and the population measure (share of adults whose Phenotypic Age
exceeds chronological age, the numerator/denominator a payer and provider would contract on).
Run: python3 fhir_measure.py   ->  results/fhir_measure.json
"""
import json, os, datetime as dt
import numpy as np, pandas as pd
from surrogate_bench import phenoage

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
SEED = 20261218

# analyte: (LOINC, display, SI unit, conventional unit, factor conventional->SI)
LABS = {
    "LBDSALSI": ("1751-7", "Albumin [Mass/volume] in Serum or Plasma", "g/L", "g/dL", 10.0),
    "LBDSCRSI": ("2160-0", "Creatinine [Mass/volume] in Serum or Plasma", "umol/L", "mg/dL", 88.4),
    "LBDSGLSI": ("2345-7", "Glucose [Mass/volume] in Serum or Plasma", "mmol/L", "mg/dL", 0.05551),
    "LBXCRP":   ("1988-5", "C reactive protein [Mass/volume] in Serum or Plasma", "mg/dL", "mg/L", 0.1),
    "LBXLYPCT": ("736-9", "Lymphocytes/100 leukocytes in Blood by Automated count", "%", "%", 1.0),
    "LBXMCVSI": ("787-2", "MCV [Entitic volume] by Automated count", "fL", "fL", 1.0),
    "LBXRDW":   ("788-0", "Erythrocyte distribution width [Ratio] by Automated count", "%", "%", 1.0),
    "LBXSAPSI": ("6768-6", "Alkaline phosphatase [Enzymatic activity/volume] in Serum or Plasma", "U/L", "U/L", 1.0),
    "LBXWBCSI": ("6690-2", "Leukocytes [#/volume] in Blood by Automated count", "10*3/uL", "10*3/uL", 1.0),
}
# UCUM unit -> factor to the reference (SI) unit, per LOINC; the reader uses only this table
UCUM_TO_REF = {loinc: {si: 1.0, conv: f} for _, (loinc, _, si, conv, f) in LABS.items()}
LOINC_TO_COL = {loinc: col for col, (loinc, *_r) in LABS.items()}
OBS_DATE = dt.date(2008, 6, 15)


def birthdate_for(age_years, rng):
    """A birth date that makes the participant exactly age_years old on OBS_DATE."""
    days_into_year = int(rng.integers(1, 364))
    b = OBS_DATE - dt.timedelta(days=days_into_year)
    if (b.month, b.day) == (2, 29):
        b -= dt.timedelta(days=1)
    return b.replace(year=b.year - int(age_years))


def bundle_for(row, rng):
    pid = f"nhanes-{int(row.SEQN)}"
    ents = [{"resource": {"resourceType": "Patient", "id": pid,
                          "meta": {"profile": ["http://hl7.org/fhir/us/core/StructureDefinition/us-core-patient"]},
                          "birthDate": birthdate_for(row.RIDAGEYR, rng).isoformat()}}]
    for i, (col, (loinc, disp, si, conv, f)) in enumerate(LABS.items()):
        use_conv = bool(rng.integers(0, 2))
        unit = conv if use_conv else si
        val = float(getattr(row, col)) / f if use_conv else float(getattr(row, col))
        ents.append({"resource": {
            "resourceType": "Observation", "id": f"{pid}-{i}", "status": "final",
            "meta": {"profile": ["http://hl7.org/fhir/us/core/StructureDefinition/us-core-observation-lab"]},
            "category": [{"coding": [{"system": "http://terminology.hl7.org/CodeSystem/observation-category", "code": "laboratory"}]}],
            "code": {"coding": [{"system": "http://loinc.org", "code": loinc, "display": disp}]},
            "subject": {"reference": f"Patient/{pid}"},
            "effectiveDateTime": OBS_DATE.isoformat(),
            "valueQuantity": {"value": val, "unit": unit, "system": "http://unitsofmeasure.org", "code": unit}}})
    return {"resourceType": "Bundle", "type": "collection", "id": pid, "entry": ents}


def measure_from_bundle(b):
    """Reads only the FHIR bundle. Returns (phenotypic_age, chronological_age)."""
    pat = next(e["resource"] for e in b["entry"] if e["resource"]["resourceType"] == "Patient")
    vals, when = {}, None
    for e in b["entry"]:
        r = e["resource"]
        if r["resourceType"] != "Observation" or r["status"] != "final":
            continue
        code = next(c["code"] for c in r["code"]["coding"] if c["system"] == "http://loinc.org")
        q = r["valueQuantity"]
        assert q["system"] == "http://unitsofmeasure.org"
        vals[LOINC_TO_COL[code]] = q["value"] * UCUM_TO_REF[code][q["code"]]
        when = dt.date.fromisoformat(r["effectiveDateTime"][:10])
    bd = dt.date.fromisoformat(pat["birthDate"])
    age = when.year - bd.year - ((when.month, when.day) < (bd.month, bd.day))
    vals["RIDAGEYR"] = age
    row = pd.DataFrame([vals])
    return float(phenoage(row).iloc[0]), age


def main():
    df, _, _ = pd.read_pickle(os.path.join(D, "_cohort_cache.pkl"))
    need = list(LABS)
    df = df[(df.RIDAGEYR >= 20) & (df.RIDAGEYR <= 84)].dropna(subset=need)
    df = df[df.LBXCRP > 0].copy()
    df["ref"] = phenoage(df)
    df = df[np.isfinite(df.ref)]
    val = df[df.cycle >= 4].copy()  # the same 2005-2010 hold-out the surrogate is validated on

    rng = np.random.default_rng(SEED)
    path = os.path.join(D, "fhir_holdout.ndjson")
    n_conv = 0
    with open(path, "w") as fh:
        for row in val.itertuples(index=False):
            b = bundle_for(row, rng)
            n_conv += sum(1 for e in b["entry"][1:] if e["resource"]["valueQuantity"]["code"] != LABS[LOINC_TO_COL[e["resource"]["code"]["coding"][0]["code"]]][2])
            fh.write(json.dumps(b) + "\n")

    fhir, ages = [], []
    with open(path) as fh:
        for line in fh:
            p, a = measure_from_bundle(json.loads(line))
            fhir.append(p); ages.append(a)
    fhir = np.array(fhir); ages = np.array(ages)
    ref = val.ref.values; chron = val.RIDAGEYR.values.astype(int)
    diff = np.abs(fhir - ref)
    num_ref = int((ref > chron).sum()); num_fhir = int((fhir > ages).sum())
    out = {
        "run": dt.datetime.now().isoformat(timespec="seconds"), "seed": SEED,
        "cohort": "NHANES 2005-2010 hold-out (cycles 4-6), adults 20-84 with all nine labs; same hold-out as surrogate_bench.py",
        "patients": int(len(val)), "observations": int(len(val) * len(LABS)),
        "observations_in_conventional_units": int(n_conv),
        "age_from_birthDate_matches": int((ages == chron).sum()),
        "per_patient_max_abs_diff_years": float(diff.max()),
        "patients_within_1e-6_years": int((diff < 1e-6).sum()),
        "measure": {"definition": "adults whose Phenotypic Age exceeds chronological age",
                    "denominator": int(len(val)), "numerator_reference": num_ref, "numerator_fhir": num_fhir,
                    "rate_reference": round(num_ref / len(val), 6), "rate_fhir": round(num_fhir / len(val), 6)},
        "standards": "FHIR R4 Bundle; US Core Patient and Laboratory Result Observation profiles; LOINC; UCUM",
    }
    assert out["patients_within_1e-6_years"] == out["patients"], "FHIR measure disagrees with reference"
    assert num_ref == num_fhir
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", "fhir_measure.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
