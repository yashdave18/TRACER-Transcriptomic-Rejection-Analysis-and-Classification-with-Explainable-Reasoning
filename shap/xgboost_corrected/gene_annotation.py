from pathlib import Path
import pandas as pd
import mygene

# -----------------------------------
# 1. Paths
# -----------------------------------

BASE_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = BASE_DIR / "outputs"

FILES = [
    "global_gene_importance.csv",
    "gene_importance_ABMR.csv",
    "gene_importance_NR.csv",
    "gene_importance_TCMR.csv",
]

mg = mygene.MyGeneInfo()

# -----------------------------------
# 2. Collect unique Entrez IDs
# -----------------------------------

tables = {}
all_gene_ids = set()

for filename in FILES:
    path = OUTPUT_DIR / filename

    df = pd.read_csv(path, dtype={"gene": str})
    df["gene"] = df["gene"].str.strip()

    tables[filename] = df
    all_gene_ids.update(df["gene"].dropna())

print(f"Unique Entrez IDs: {len(all_gene_ids)}")

# -----------------------------------
# 3. Query MyGene.info
# -----------------------------------

results = mg.querymany(
    sorted(all_gene_ids),
    scopes="entrezgene",
    fields="symbol,name,entrezgene,taxid",
    species="human",
    as_dataframe=False,
    verbose=False,
)

# -----------------------------------
# 4. Build mapping table
# -----------------------------------

records = []

for result in results:
    if result.get("notfound"):
        continue

    # Keep only human genes
    if result.get("taxid") != 9606:
        continue

    records.append({
        "gene": str(result["query"]),
        "gene_symbol": result.get("symbol"),
        "gene_description": result.get("name"),
    })

mapping = pd.DataFrame(
    records,
    columns=["gene", "gene_symbol", "gene_description"]
).drop_duplicates(subset=["gene"])

mapping.to_csv(
    OUTPUT_DIR / "entrez_gene_mapping.csv",
    index=False
)

print(f"Mapped genes: {len(mapping)}")

# -----------------------------------
# 5. Annotate SHAP importance tables
# -----------------------------------

for filename, df in tables.items():

    annotated = df.merge(
        mapping,
        on="gene",
        how="left",
        validate="many_to_one"
    )

    annotated = annotated[
        ["gene", "gene_symbol", "gene_description", "mean_abs_shap"]
    ]

    output_name = filename.replace(".csv", "_annotated.csv")

    annotated.to_csv(
        OUTPUT_DIR / output_name,
        index=False
    )

    print(f"\nSaved: {output_name}")
    print(annotated.head(10).to_string(index=False))

print("\nGene annotation completed.")