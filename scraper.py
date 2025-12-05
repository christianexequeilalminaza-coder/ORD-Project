import json
import base64
import argparse
from urllib.parse import urlencode
from urllib.request import urlopen, Request

from ord_schema.proto import reaction_pb2


def _get(url):
    req = Request(url, headers={"Accept": "application/json"})
    with urlopen(req) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _parse_dataset_id(value):
    if not value:
        return None
    if "ord_dataset-" in value:
        if "/dataset/" in value:
            return value.split("/dataset/")[-1].strip()
        return value.strip()
    return None


def _choose_dataset(api_base):
    datasets = _get(f"{api_base}/datasets")
    for ds in datasets:
        if ds.get("num_reactions") == 100:
            return ds["dataset_id"]
    if datasets:
        return datasets[0]["dataset_id"]
    raise RuntimeError("No datasets available")


def _identifier_value(comp):
    smiles = None
    name = None
    for ident in comp.identifiers:
        type_name = None
        try:
            type_name = reaction_pb2.CompoundIdentifier.Type.Name(ident.type)
        except Exception:
            type_name = None
        if type_name == "SMILES" and ident.value:
            smiles = ident.value
        elif type_name == "NAME" and ident.value and name is None:
            name = ident.value
    if smiles:
        return smiles
    if name:
        return name
    if comp.identifiers:
        return comp.identifiers[0].value
    return None


def _role_name(comp):
    role_map = {0: "UNSPECIFIED", 1: "REACTANT", 2: "REAGENT", 3: "SOLVENT", 4: "CATALYST"}
    return role_map.get(comp.reaction_role, str(comp.reaction_role))


def _extract_raw(reaction):
    raw = {
        "base": [],
        "solvent": [],
        "amine": [],
        "aryl halide": [],
        "metal": [],
        "ligand": [],
        "carboxylic acid": [],
        "additive": [],
        "activation agent": [],
        "m1": [],
        "m2": [],
        "m3": [],
        "m4": [],
        "m5": [],
        "m6": [],
        "m7": [],
        "m1_m4": [],
        "m1_m3": [],
        "m2_m3": [],
        "m1_m2_m3_m6": [],
        "m1_m6_m2": [],
        "m1_m2_m7": [],
        "m2_m4": [],
    }
    for label, rxn_input in reaction.inputs.items():
        l = label.lower()
        for comp in rxn_input.components:
            v = _identifier_value(comp)
            if not v:
                continue
            role = _role_name(comp)
            if "base" in l:
                raw["base"].append({"value": v, "reaction_role": role})
            elif "solvent" in l or role == "SOLVENT":
                raw["solvent"].append({"value": v, "reaction_role": role})
            elif "amine" in l:
                raw["amine"].append({"value": v, "reaction_role": role})
            elif ("aryl" in l and ("halide" in l or "bromide" in l or "chloride" in l or "iodide" in l)) or "aryl halide" in l:
                raw["aryl halide"].append({"value": v, "reaction_role": role})
            elif "ligand" in l:
                raw["ligand"].append({"value": v, "reaction_role": role})
            elif "catalyst" in l or "metal" in l or role == "CATALYST":
                raw["metal"].append({"value": v, "reaction_role": role})
            elif "carboxylic acid" in l:
                raw["carboxylic acid"].append({"value": v, "reaction_role": role})
            elif "additive" in l:
                raw["additive"].append({"value": v, "reaction_role": role})
            elif "activation agent" in l:
                raw["activation agent"].append({"value": v, "reaction_role": role})
            elif l == "m1" or "m1" in l.split():
                raw["m1"].append({"value": v, "reaction_role": role})
            elif l == "m2" or "m2" in l.split():
                raw["m2"].append({"value": v, "reaction_role": role})
            elif l == "m3" or "m3" in l.split():
                raw["m3"].append({"value": v, "reaction_role": role})
            elif l == "m4" or "m4" in l.split():
                raw["m4"].append({"value": v, "reaction_role": role})
            elif l == "m5" or "m5" in l.split():
                raw["m5"].append({"value": v, "reaction_role": role})
            elif l == "m6" or "m6" in l.split():
                raw["m6"].append({"value": v, "reaction_role": role})
            elif l == "m7" or "m7" in l.split():
                raw["m7"].append({"value": v, "reaction_role": role})
            elif "m1_m4" in l:
                raw["m1_m4"].append({"value": v, "reaction_role": role})
            elif "m1_m3" in l:
                raw["m1_m3"].append({"value": v, "reaction_role": role})
            elif "m2_m3" in l:
                raw["m2_m3"].append({"value": v, "reaction_role": role})
            elif "m1_m2_m3_m6" in l:
                raw["m1_m2_m3_m6"].append({"value": v, "reaction_role": role})
            elif "m1_m6_m2" in l:
                raw["m1_m6_m2"].append({"value": v, "reaction_role": role})
            elif "m1_m2_m7" in l:
                raw["m1_m2_m7"].append({"value": v, "reaction_role": role})
            elif "m2_m4" in l:
                raw["m2_m4"].append({"value": v, "reaction_role": role})
    return raw


def scrape(api_base="https://open-reaction-database.org/api", dataset_id=None, base_smiles=None, limit=100):
    if not dataset_id:
        dataset_id = _choose_dataset(api_base)
    ds_name = None
    ds_count = None
    try:
        datasets = _get(f"{api_base}/datasets")
        for ds in datasets:
            if ds.get("dataset_id") == dataset_id:
                ds_name = ds.get("name")
                ds_count = ds.get("num_reactions")
                break
    except Exception:
        ds_name = None
        ds_count = None
    if isinstance(ds_count, int) and ds_count > 0:
        limit = min(limit, ds_count)
    params = {"dataset_id": dataset_id, "limit": limit}
    if base_smiles:
        params["component"] = f"{base_smiles};INPUT;exact"
    url = f"{api_base}/query?{urlencode(params)}"
    results = _get(url)
    data = []
    for item in results:
        proto_bytes = base64.b64decode(item["proto"]) if isinstance(item["proto"], str) else item["proto"]
        rxn = reaction_pb2.Reaction.FromString(proto_bytes)
        raw = _extract_raw(rxn)
        raw = {k: v for k, v in raw.items() if v}
        entry = {"raw": raw}
        if ds_name:
            entry["Dataset Name"] = ds_name
        data.append(entry)
    return data


def main():
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("items", nargs="*")
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--api", default="https://open-reaction-database.org/api")
    parser.add_argument("--out", default="results.json")
    parser.add_argument("--base")
    args = parser.parse_args()

    dataset_ids = []
    base_smiles = args.base
    for item in args.items:
        parsed = _parse_dataset_id(item)
        if parsed:
            dataset_ids.append(parsed)
        elif not base_smiles:
            base_smiles = item
    if not dataset_ids:
        dataset_ids = [_choose_dataset(args.api)]

    all_data = []
    for did in dataset_ids:
        all_data.extend(scrape(api_base=args.api, dataset_id=did, base_smiles=base_smiles, limit=args.limit))
    with open(args.out, "w", encoding="utf-8") as f:
        json.dump(all_data, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
