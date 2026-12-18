"""XSI07 inputs: tasks/coverage_94/inputs/XSI07/sea_level_seasonal.csv (mean seasonal cycle of the tide gauge, monthly
anomalies in centimetres relative to mean sea level) and piezometers.csv (the two observation points)."""
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "inputs" / "XSI07"
OUT.mkdir(parents=True, exist_ok=True)
ANOM_CM = [7.5, 3.0, -2.5, -8.0, -11.5, -9.5, -5.0, -1.0, 4.5, 8.5, 9.0, 5.0]      # Jan ... Dec
assert abs(sum(ANOM_CM)) < 1e-9
names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
(OUT / "sea_level_seasonal.csv").write_text(
    "month,name,sea_level_anomaly_cm\n" + "".join(f"{i + 1},{n},{a:.1f}\n" for i, (n, a) in enumerate(zip(names, ANOM_CM))))
(OUT / "piezometers.csv").write_text(
    "name,x_m_inland_of_shoreline,screen_elevation_m,purpose\n"
    "P1,105,-6.5,head (top of the aquifer)\n"
    "W12,195,-35.5,salinity and pressure (base of the aquifer)\n")
print((OUT / "sea_level_seasonal.csv").read_text())
print((OUT / "piezometers.csv").read_text())
