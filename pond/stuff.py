import matplotlib.pyplot as plt
import numpy as np


def create_distance_array(rows, cols, max_depth):
    """Create a 2D array with values based on distance from center.

    Parameters:
    rows (int): Number of rows in the array
    cols (int): Number of columns in the array
    max_depth (float): Maximum value at the center

    Returns:
    np.ndarray: 2D array with distance-based values (0 at edges, max_depth at center)
    """
    center_row, center_col = rows // 2, cols // 2
    y, x = np.ogrid[:rows, :cols]
    distances = np.sqrt((x - center_col) ** 2 + (y - center_row) ** 2)
    max_distance = np.sqrt(center_row**2 + center_col**2)
    array_2d = max_depth * (1 - distances / max_distance)
    return array_2d


def create_border_mask(rows, cols):
    """Create a 2D array with 1s everywhere except 0s at the borders.

    Parameters:
    rows (int): Number of rows in the array
    cols (int): Number of columns in the array

    Returns:
    np.ndarray: 2D array with 1s in the interior and 0s at the borders
    """
    mask = np.ones((rows, cols))
    mask[0, :] = 0  # Top border
    mask[-1, :] = 0  # Bottom border
    mask[:, 0] = 0  # Left border
    mask[:, -1] = 0  # Right border
    return mask


def plot_bathymetry(h):
    """Plot the bathymetry array as a 2D heatmap.

    Parameters:
    h (np.ndarray): 2D array to plot
    """
    plt.figure(figsize=(8, 6))
    plt.imshow(h, cmap="viridis", origin="lower")
    plt.colorbar(label="Depth")
    plt.title("Bathymetry")
    plt.xlabel("X")
    plt.ylabel("Y")
    plt.show()


def plot_profile(h, y_index):
    """Plot a cross-sectional profile of h at a specific Y index.

    Parameters:
    h (np.ndarray): 2D array to plot
    y_index (int): Y index for the cross-section
    """
    plt.figure(figsize=(10, 4))
    plt.plot(h[y_index, :])
    plt.title(f"Bathymetry Profile at Y={y_index}")
    plt.xlabel("X Index")
    plt.ylabel("Depth")
    plt.grid(True)
    plt.show()


def calculate_bbox(lat, lon, rows, rows_meters, cols, cols_meters):
    """Calculate lat/lon boundaries and grids of a rectangle centered at a point.

    Parameters:
    lat (float): Center latitude in degrees
    lon (float): Center longitude in degrees
    rows (int): Number of rows in the grid
    rows_meters (float): Height of the rectangle in meters
    cols (int): Number of columns in the grid
    cols_meters (float): Width of the rectangle in meters

    Returns:
    tuple: (lats, lons) where lats and lons are 2D numpy arrays of shape (rows, cols)
    """
    # Meters per degree of latitude (approximately constant)
    meters_per_degree_lat = 111320

    # Meters per degree of longitude (varies with latitude)
    meters_per_degree_lon = 111320 * np.cos(np.radians(lat))

    # Half the dimensions
    half_rows_meters = rows_meters / 2
    half_cols_meters = cols_meters / 2

    # Calculate degree offsets
    delta_lat = half_rows_meters / meters_per_degree_lat
    delta_lon = half_cols_meters / meters_per_degree_lon

    # Calculate boundaries
    lat_min = lat - delta_lat
    lat_max = lat + delta_lat
    lon_min = lon - delta_lon
    lon_max = lon + delta_lon

    # Create evenly spaced 1D arrays
    lats_1d = np.linspace(lat_min, lat_max, rows)
    lons_1d = np.linspace(lon_min, lon_max, cols)

    # Create 2D grids
    lons, lats = np.meshgrid(lons_1d, lats_1d)

    return lats, lons
