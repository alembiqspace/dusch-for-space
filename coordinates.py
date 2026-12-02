import math
import numpy as np
from constants_and_models import CoordinateSystem, EarthFormMode, EarthModel, Launchpad


def earth_radius(
    lat_geodetic: float,
    form_mode: EarthFormMode,
    model: EarthModel,
    dr_meters: float = 0.0,
) -> float:
    """Возвращает радиус поверхности Земли [м] для заданной формы и геодезической широты."""
    if form_mode is EarthFormMode.FLAT:
        r = 0.0
    elif form_mode is EarthFormMode.SPHERICAL:
        r = model.r_sphere
    elif form_mode is EarthFormMode.ELLIPSOIDAL:
        s2 = math.sin(lat_geodetic) ** 2
        c2 = 1.0 - s2
        e2 = model.e2
        r = model.a * math.sqrt((c2 + (1.0 - e2) ** 2 * s2) / (1.0 - e2 * s2))
    else:
        raise ValueError(f"Неизвестная форма Земли: {form_mode}")

    return r + dr_meters


def geo_to_ecef(height: float, lat: float, lon: float, model: EarthModel) -> np.ndarray:
    """Перевод геодезических координат (H [м], lat [рад], lon [рад]) в ECEF [м]."""
    e2 = model.e2
    s_fi, c_fi = math.sin(lat), math.cos(lat)
    s_la, c_la = math.sin(lon), math.cos(lon)

    n_g = model.a / math.sqrt(1.0 - e2 * s_fi ** 2)
    x = (n_g + height) * c_fi * c_la
    y = (n_g + height) * c_fi * s_la
    z = (n_g * (1.0 - e2) + height) * s_fi
    return np.array([x, y, z], dtype=float)


def ecef_to_geo(xyz_ecef: np.ndarray, model: EarthModel) -> tuple[float, float, float]:
    """Перевод ECEF [м] в геодезические координаты (height [м], lat [рад], lon [рад])."""
    x, y, z = float(xyz_ecef[0]), float(xyz_ecef[1]), float(xyz_ecef[2])
    lon = math.atan2(y, x)
    p_xy = math.hypot(x, y)

    if p_xy == 0.0 and z == 0.0:
        return -model.a * (1.0 - model.alpha), 0.0, lon

    e2 = model.e2
    # Итерационный расчёт геодезической широты (сходится за 4-6 итераций с точностью до 1e-13 рад)
    lat = math.atan2(z, p_xy * (1.0 - e2))
    for _ in range(8):
        s_fi = math.sin(lat)
        n_g = model.a / math.sqrt(1.0 - e2 * s_fi ** 2)
        lat_next = math.atan2(z + e2 * n_g * s_fi, p_xy)
        if abs(lat_next - lat) < 1e-13:
            lat = lat_next
            break
        lat = lat_next

    s_fi, c_fi = math.sin(lat), math.cos(lat)
    n_g = model.a / math.sqrt(1.0 - e2 * s_fi ** 2)
    if abs(c_fi) > 1e-9:
        height = p_xy / c_fi - n_g
    else:
        height = abs(z) - n_g * (1.0 - e2)

    return height, lat, lon


def ecef_to_eci(xyz_ecef: np.ndarray, time_s: float, model: EarthModel) -> np.ndarray:
    """Перевод из земной СК (ECEF) в инерциальную геоцентрическую СК (ECI) на момент time_s."""
    angle = model.omega * time_s
    c_a, s_a = math.cos(angle), math.sin(angle)
    x, y, z = float(xyz_ecef[0]), float(xyz_ecef[1]), float(xyz_ecef[2])
    return np.array([
        x * c_a - y * s_a,
        x * s_a + y * c_a,
        z,
    ], dtype=float)


def eci_to_ecef(xyz_eci: np.ndarray, time_s: float, model: EarthModel) -> np.ndarray:
    """Перевод из инерциальной СК (ECI) в земную СК (ECEF) на момент time_s."""
    angle = -model.omega * time_s
    c_a, s_a = math.cos(angle), math.sin(angle)
    x, y, z = float(xyz_eci[0]), float(xyz_eci[1]), float(xyz_eci[2])
    return np.array([
        x * c_a - y * s_a,
        x * s_a + y * c_a,
        z,
    ], dtype=float)


def eci_to_launch_matrix(launchpad: Launchpad) -> np.ndarray:
    """Матрица перехода из ECI в стартовую СК (X - вдоль азимута, Y - вверх, Z - вправо)."""
    s_fi, c_fi = math.sin(launchpad.lat0), math.cos(launchpad.lat0)
    s_la, c_la = math.sin(launchpad.lon0), math.cos(launchpad.lon0)
    s_az, c_az = math.sin(launchpad.az0), math.cos(launchpad.az0)

    # Единичные векторы осей стартовой СК в базисе ECI
    e_up = np.array([c_fi * c_la, c_fi * s_la, s_fi], dtype=float)
    e_north = np.array([-s_fi * c_la, -s_fi * s_la, c_fi], dtype=float)
    e_east = np.array([-s_la, c_la, 0.0], dtype=float)

    e_x = c_az * e_north + s_az * e_east  # Вдоль азимута пуска
    e_y = e_up                             # Вверх по местной вертикали
    e_z = np.cross(e_x, e_y)               # Правая тройка

    # Строки матрицы — базисные векторы стартовой СК в ECI
    return np.vstack([e_x, e_y, e_z])


def eci_to_launch(xyz_eci: np.ndarray, launchpad: Launchpad) -> np.ndarray:
    """Перевод вектора из ECI в стартовую СК."""
    return eci_to_launch_matrix(launchpad) @ np.asarray(xyz_eci, dtype=float)


def launch_to_eci(xyz_launch: np.ndarray, launchpad: Launchpad) -> np.ndarray:
    """Перевод вектора из стартовой СК в ECI."""
    return eci_to_launch_matrix(launchpad).T @ np.asarray(xyz_launch, dtype=float)


def transform_vector(
    vec: np.ndarray,
    from_cs: CoordinateSystem,
    to_cs: CoordinateSystem,
    time_s: float,
    launchpad: Launchpad,
    model: EarthModel,
) -> np.ndarray:
    """Универсальный пересчёт вектора (например, ускорения) между поддерживаемыми СК."""
    v = np.asarray(vec, dtype=float)
    if from_cs is to_cs:
        return v.copy()

    # Сначала переводим вектор в ECI (сохраняя ориентацию осей)
    if from_cs is CoordinateSystem.ECI:
        v_eci = v
    elif from_cs is CoordinateSystem.ECEF:
        v_eci = ecef_to_eci(v, time_s, model)
    elif from_cs is CoordinateSystem.LAUNCH:
        v_eci = launch_to_eci(v, launchpad)
    elif from_cs is CoordinateSystem.GEO:
        raise ValueError("Направленный вектор не задаётся в геодезических координатах GEO.")
    else:
        raise ValueError(f"Неизвестная СК: {from_cs}")

    # Затем из ECI в целевую СК
    if to_cs is CoordinateSystem.ECI:
        return v_eci
    if to_cs is CoordinateSystem.ECEF:
        return eci_to_ecef(v_eci, time_s, model)
    if to_cs is CoordinateSystem.LAUNCH:
        return eci_to_launch(v_eci, launchpad)
    if to_cs is CoordinateSystem.GEO:
        raise ValueError("Направленный вектор не возвращается в геодезических координатах GEO.")

    raise ValueError(f"Неизвестная СК: {to_cs}")