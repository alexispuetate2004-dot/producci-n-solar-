import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from datetime import datetime

# 1. Entrada de datos del usuario

lat = float(input("Ingrese la latitud en grados decimales: "))
lon = float(input("Ingrese la longitud en grados decimales: "))
fecha_str = input("Ingrese la fecha en formato 'YYYY-MM-DD': ")
inclinacion_panel = float(input("Ingrese la inclinación del panel en grados: "))
azimut_panel = float(input("Ingrese el azimut del panel en grados: "))
area_panel = float(input("Ingrese el área del panel: "))
ef_panel = float(input("Ingrese la eficiencia del panel: "))

# 2. Parámetros iniciales

albedo = 0.2
lat_rad = np.deg2rad(lat)
beta = np.deg2rad(inclinacion_panel)
gamma = np.deg2rad(azimut_panel)

# 3. Tiempo y fecha

Tiempo = np.arange(0, 24, 0.25)
fecha_base = datetime.strptime(fecha_str, "%Y-%m-%d")

# 4. Cálculos astronómicos

dia_de_hoy = fecha_base.timetuple().tm_yday
delta = 23.45 * np.sin(np.deg2rad(360 * (284 + dia_de_hoy) / 365))
delta_rad = np.deg2rad(delta)

# Ecuación del tiempo (corrige variaciones en la hora solar)

B = 2 * np.pi * (dia_de_hoy - 81) / 364
ET = 9.87 * np.sin(2*B) - 7.53 * np.cos(B) - 1.5 * np.sin(B)

# Corrección por longitud del meridiano local

merid_huso = round(lon / 15) * 15
corr_long = (merid_huso - lon) / 15

# Hora solar y ángulo horario

Hora_solar = Tiempo + corr_long + ET/60
HRA = np.deg2rad(15 * (Hora_solar - 12))

# 5. Posición solar

sin_alt = (np.sin(delta_rad)*np.sin(lat_rad) +
           np.cos(delta_rad)*np.cos(lat_rad)*np.cos(HRA))
alt_solar = np.rad2deg(np.arcsin(np.clip(sin_alt, 0, 1)))

# Azimut solar (dirección del sol respecto al norte)

az_solar_rad = np.arctan2(
    -np.sin(HRA),
    np.cos(HRA)*np.sin(lat_rad) - np.tan(delta_rad)*np.cos(lat_rad)
)
az_solar = (np.rad2deg(az_solar_rad) + 360) % 360

# 6. Cálculo de irradiancia

DNI = np.zeros_like(sin_alt)
positive = sin_alt > 0
DNI[positive] = 1.4883 * (0.7 ** (sin_alt[positive] ** -0.678)) * 1000.0
DHI = 0.15 * DNI
GHI = DNI * sin_alt + DHI

# 7. Irradiancia sobre panel inclinado


cos_theta = (
    np.sin(delta_rad)*np.sin(lat_rad)*np.cos(beta)
    - np.sin(delta_rad)*np.cos(lat_rad)*np.sin(beta)*np.cos(gamma)
    + np.cos(delta_rad)*np.cos(lat_rad)*np.cos(beta)*np.cos(HRA)
    + np.cos(delta_rad)*np.sin(lat_rad)*np.sin(beta)*np.cos(gamma)*np.cos(HRA)
    + np.cos(delta_rad)*np.sin(beta)*np.sin(gamma)*np.sin(HRA)
)
cos_theta = np.clip(cos_theta, 0, None)

# Irradiancia total sobre el plano inclinado

G_tilt = DNI * cos_theta + DHI*(1 + np.cos(beta))/2 + GHI*albedo*(1 - np.cos(beta))/2

# 8. Potencia y energía

P_teo = G_tilt * area_panel * (ef_panel/100) / 1000.0

# Potencia "real" con pequeñas variaciones para simular condiciones reales

P_real = P_teo * (0.95 + 0.05 * np.sin(np.linspace(0, 4*np.pi, len(P_teo))))

dt = 0.25
E_teo_kwh = np.trapz(P_teo, dx=dt)
E_real_kwh = np.trapz(P_real, dx=dt)

# 9. Mostrar resultados

print(f"Ubicación: Lat {lat}°, Lon {lon}°")
print(f"Fecha: {fecha_str}")
print(f"Panel: {area_panel} m², {ef_panel}% eficiencia")
print(f"Orientación: {inclinacion_panel}° inclinación, {azimut_panel}° azimut")
print(f"Energía total teórica: {E_teo_kwh:.3f} kWh")
print(f"Energía total real (simulada): {E_real_kwh:.3f} kWh")

# 10. Guardar resultados en Excel

fechas = [fecha_base + pd.Timedelta(minutes=15*i) for i in range(len(Tiempo))]

df = pd.DataFrame({
    "Fecha": fechas,
    "Hora_decimal": Tiempo,
    "Altitud_solar_deg": alt_solar,
    "Azimut_solar_deg": az_solar,
    "DNI_Wm2": DNI,
    "DHI_Wm2": DHI,
    "GHI_Wm2": GHI,
    "Produccion_Teorica_kW": P_teo,
    "Produccion_Real_kW": P_real
})

df.to_excel("Resultados_produccion_solar_YULIAN_PUETATE.xlsx", index=False)

plt.figure(figsize=(12,6))
plt.plot(fechas, alt_solar, color="green", linewidth=2)
plt.title(f"Altitud solar vs Hora del día ({fecha_str})")
plt.xlabel("Hora del día")
plt.ylabel("Altitud solar (°)")
plt.grid(True)
plt.gca().xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
plt.gcf().autofmt_xdate()

# 11. Graficar resultados

plt.figure(figsize=(12,6))
plt.plot(fechas, P_teo, label="Producción Teórica", color="red", linewidth=1)
plt.plot(fechas, P_real, ".-", label="Producción Real Simulada", color="blue")
plt.title("Producción estimada del panel solar a lo largo del día")
plt.xlabel("Hora del día")
plt.ylabel("Potencia (kW)")
plt.ylim(0, max(P_teo)*1.2)
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()
