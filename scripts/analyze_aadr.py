
import pandas as pd

PATH = "data/raw/aadr/AADR_v66_p1_1240K.janno"

df = pd.read_csv(
    PATH,
    sep="\t",
    dtype=str,
    keep_default_na=False
)

# Subconjunto principal da pesquisa
ancient = df[
    df["Date_Type"].isin(["C14", "contextual"])
].copy()

print("\n=== SELECTED RECORDS ===")
print("Total:", len(df))
print("Not modern:", len(ancient))

# Ausencias por tipo de datacao
print("\n=== AVAILABILITY BY TYPE ===")

fields = [
    "AADR_Skeletal_Element",
    "AADR_Data_PID",
    "Latitude",
    "Longitude",
    "Date_C14_Labnr",
    "Date_C14_Uncal_BP",
    "Date_C14_Uncal_BP_Err"
]

for field in fields:

    missing = (
        df[field]
        .str.strip()
        .str.lower()
        .isin(["", "..", "n/a"])
    )

    print(f"\n{field}")

    print(
        pd.crosstab(
            df["Date_Type"],
            missing,
            rownames=["Tipo"],
            colnames=["Marcador de ausencia"]
        )
    )

# Consistencia cronologica
print("\n=== DATE CONSISTENCY ===")

start = pd.to_numeric(
    ancient["Date_BC_AD_Start"], errors="coerce"
)

median = pd.to_numeric(
    ancient["Date_BC_AD_Median"], errors="coerce"
)

stop = pd.to_numeric(
    ancient["Date_BC_AD_Stop"], errors="coerce"
)

valid = start.notna() & median.notna() & stop.notna()

inconsistent = valid & (
    (start > median) | (median > stop)
)

print("Intervals that can be checked:", valid.sum())
print("Inconsistent intervals:", inconsistent.sum())

print(
    ancient.loc[inconsistent, [
        "Poseidon_ID",
        "Date_BC_AD_Start",
        "Date_BC_AD_Median",
        "Date_BC_AD_Stop"
    ]].head(20).to_string(index=False)
)

# Coordenadas
print("\n=== COORDINATE VALIDITY ===")

for field, limit in [
    ("Latitude", 90),
    ("Longitude", 180)
]:

    numeric = pd.to_numeric(
        ancient[field], errors="coerce"
    )

    invalid = numeric.notna() & (
        numeric.abs() > limit
    )

    print(field, "out of range:", invalid.sum())

# Elementos anatomicos
print("\n=== SKELETAL ELEMENTS ===")

print(
    ancient["AADR_Skeletal_Element"]
    .value_counts()
    .to_string()
)

# Entidades politicas
print("\n=== POLITICAL ENTITIES ===")

print(
    ancient["AADR_Political_Entity"]
    .value_counts()
    .to_string()
)
