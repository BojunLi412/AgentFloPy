"""HSU05 inputs: monthly heat exchange of the borehole field with the aquifer (one year, repeated). Writes inputs/HSU05/."""
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "inputs" / "HSU05"
# heating year starts on 1 October; positive = heat taken from the ground, negative = heat put into the ground
LOAD = [("Oct", 31, 2100), ("Nov", 30, 4300), ("Dec", 31, 6200), ("Jan", 31, 7000), ("Feb", 28, 5600), ("Mar", 31, 3900),
        ("Apr", 30, 1700), ("May", 31, 0), ("Jun", 30, -1400), ("Jul", 31, -2600), ("Aug", 31, -2200), ("Sep", 30, -600)]

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "heat_load.csv", "w") as f:
        f.write("month,days,heat_extracted_kWh\n")
        for m, d, e in LOAD:
            f.write(f"{m},{d},{e}\n")
    assert sum(d for _, d, _ in LOAD) == 365
    print("net extraction kWh/yr", sum(e for _, _, e in LOAD))
