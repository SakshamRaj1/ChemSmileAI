import os, sqlite3
from rdkit import Chem

DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "chembl_metadata.db")

def _query(sql, params):
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    row = conn.execute(sql, params).fetchone()
    conn.close()
    return row

class _RowLike:
    def __init__(self, row):
        self._row = row
        self.index = [row["row_idx"]] if row else []
        self.empty = row is None
        self.iloc = self
    def __getitem__(self, key):
        return self._row if key == 0 else self._row[key]

class SQLiteMetadataProxy:
    def __init__(self):
        self.iloc = self
    def __getitem__(self, key):
        if isinstance(key, int):
            row = _query("SELECT * FROM metadata WHERE row_idx = ?", (int(key),))
            return dict(row) if row else {}
        if isinstance(key, _QueryCond):
            row = _query(f"SELECT * FROM metadata WHERE {key.col} = ? LIMIT 1", (key.val,))
            return _RowLike(row)
        return _ColRef(str(key))

class _QueryCond:
    def __init__(self, col, val):
        self.col, self.val = col, val

class _ColRef:
    def __init__(self, col):
        self.col = col
    def __eq__(self, other):
        return _QueryCond(self.col, other)

df_metadata = SQLiteMetadataProxy()

def get_chemblid_from_smiles_locally(smiles):
    row = _query("SELECT chembl_id FROM metadata WHERE canonical_smiles = ? LIMIT 1", (smiles,))
    return str(row["chembl_id"]) if row and row["chembl_id"] else "NOVEL_QUERY"

def get_name_from_smiles_locally(smiles):
    row = _query("SELECT pref_name, all_synonyms FROM metadata WHERE canonical_smiles = ? LIMIT 1", (smiles,))
    return {"pref_name": row["pref_name"], "all_synonyms": row["all_synonyms"]} if row else "No preferred name found"

def get_pref_name_from_smiles_locally(smiles):
    row = _query("SELECT pref_name FROM metadata WHERE canonical_smiles = ? LIMIT 1", (smiles,))
    return {"pref_name": row["pref_name"] or "No preferred name found"} if row else "No preferred name found"

def get_smiles_from_chemblid_locally(chembl_id):
    row = _query("SELECT canonical_smiles FROM metadata WHERE chembl_id = ? LIMIT 1", (chembl_id,))
    return row["canonical_smiles"] if row and row["canonical_smiles"] else "No preferred SMILES found"

def get_name_from_chemblid_locally(chembl_id):
    row = _query("SELECT all_synonyms, pref_name FROM metadata WHERE chembl_id = ? LIMIT 1", (chembl_id,))
    return (row["all_synonyms"], row["pref_name"]) if row else "No preferred name found"

def get_smiles_from_name_locally(name):
    row = _query("SELECT canonical_smiles FROM metadata WHERE pref_name = ? LIMIT 1", (name,))
    return row["canonical_smiles"] if row and row["canonical_smiles"] else "No preferred SMILES found"

def get_chemblid_from_name_locally(name):
    row = _query("SELECT chembl_id FROM metadata WHERE pref_name = ? LIMIT 1", (name,))
    return str(row["chembl_id"]) if row and row["chembl_id"] else "NOVEL_QUERY"

def get_all_details_from_chemblid_locally(clean_str):
    chembl_id = clean_str.strip()
    row = _query("SELECT canonical_smiles, pref_name, all_synonyms FROM metadata WHERE chembl_id = ? LIMIT 1", (chembl_id,))
    if row:
        return {"chemblid": chembl_id, "smiles": row["canonical_smiles"] or "None", "pref_name": row["pref_name"] or "None", "all_synonyms": row["all_synonyms"] or "None"}
    return "Invalid CHEMBL ID"

def get_all_details_from_smiles_locally(clean_str):
    smiles = clean_str.strip()
    row = _query("SELECT chembl_id, pref_name, all_synonyms FROM metadata WHERE canonical_smiles = ? LIMIT 1", (smiles,))
    if row:
        return {"chemblid": str(row["chembl_id"]) if row["chembl_id"] else "No CHEMBL ID exists", "smiles": smiles, "pref_name": row["pref_name"] or "No preferred name found", "all_synonyms": row["all_synonyms"] or "No preferred name found"}
    return {"chemblid": "No CHEMBL ID exists", "smiles": smiles, "pref_name": "No preferred name found", "all_synonyms": "No preferred name found"}

def get_all_details_from_name_locally(clean_str):
    name = clean_str.strip()
    row = _query("SELECT chembl_id, canonical_smiles, pref_name, all_synonyms FROM metadata WHERE pref_name = ? OR all_synonyms = ? LIMIT 1", (name, name))
    if row:
        return {"chemblid": row["chembl_id"] or "None", "smiles": row["canonical_smiles"] or "None", "pref_name": row["pref_name"] or "None", "all_synonyms": row["all_synonyms"] or "None"}
    return "Invalid CHEMBL ID"

def one_function_to_identify_input(input_str):
    clean_str = input_str.strip()
    check_str = clean_str.upper()
    if clean_str[6:].isdigit() or check_str.startswith("CHEMBL"):
        try:
            return get_all_details_from_chemblid_locally("".join(clean_str.upper().split()))
        except Exception:
            return "Invalid CHEMBL ID"
    smiles_indicators = {"=", "#", "@", "(", ")", "[", "]", "c", "n", "o", "s"}
    if any(c in smiles_indicators for c in clean_str) or any(c.isdigit() for c in clean_str):
        try:
            if Chem.MolFromSmiles(clean_str) is None:
                return False
            return get_all_details_from_smiles_locally(clean_str)
        except Exception:
            return False
    if clean_str.isalpha() or " " in clean_str:
        try:
            return get_all_details_from_name_locally(clean_str)
        except Exception:
            return "Invalid CHEMBL ID"
