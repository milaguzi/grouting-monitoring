"""Plot reference-style 3D resistivity-difference inversion figures.

This script reproduces the final visualization style used for the
front-locked hydraulic-prior time-lapse inversion:

1. Read the EIDORS result saved by run_hydraulic_constrained_tl_inversion.
2. Convert conductivity change to resistivity difference:
       |Delta rho| = |1/(sigma0 + Delta sigma) - 1/sigma0|.
3. Interpolate element values onto a regular 3D grid.
4. Extract smooth 3D isosurfaces with marching cubes.
5. Save four single-time images and one four-panel summary.

The plots are intended for presentation/paper figures, not for numerical
post-processing. The inversion result itself remains the .mat file.
"""

from pathlib import Path

import h5py
import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm, colors, font_manager
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from skimage.measure import marching_cubes


BASE_DIR = Path(r"D:\new_modle\bottom_connected_fixed54")
RESULT_FILE = BASE_DIR / "eidors_fixed54_hydraulic_prior_tl_front_locked.mat"
OUT_PANEL = BASE_DIR / "front_locked_resistivity_3d_like_reference_four_panel_fixed.png"

# Use a Chinese-capable font so titles and colorbar labels do not become "??".
FONT_PATH = r"C:\Windows\Fonts\msyh.ttc"

# The model size is 2 m x 2 m x 1 m, with z from -1 to 0 in the EIDORS mesh.
GRID_SHAPE = (72, 72, 42)
MODEL_LIMITS = ((0.0, 2.0), (0.0, 2.0), (-1.0, 0.0))

# Match the reference figure style: jet colormap and a common 0-90 Ohm m scale.
COLOR_LIMIT = 90.0
COLORMAP = cm.jet


def setup_font():
    """Register Microsoft YaHei for Chinese titles and labels."""
    font_manager.fontManager.addfont(FONT_PATH)
    fp = font_manager.FontProperties(fname=FONT_PATH)
    plt.rcParams["font.family"] = fp.get_name()
    plt.rcParams["axes.unicode_minus"] = False
    return fp


def load_result(result_file):
    """Load fine mesh and front-locked inversion results from the v7.3 MAT file."""
    with h5py.File(result_file, "r") as f:
        nodes = np.array(f["fmdl/nodes"]).T
        elems = np.array(f["fmdl/elems"]).T.astype(np.int64) - 1
        dsigma = np.array(f["dsigma_all"])
        sigma0 = float(np.array(f["sigma0"]).ravel()[0])
        times = np.array(f["time_indices"]).ravel().astype(int)
    centers = nodes[elems].mean(axis=1)
    return centers, dsigma, sigma0, times


def conductivity_to_abs_resistivity_change(dsigma, sigma0):
    """Convert Delta sigma on fine elements to |Delta rho| in Ohm m."""
    rho0 = 1.0 / sigma0
    rho_tl = 1.0 / np.maximum(sigma0 + dsigma, 1e-12)
    return np.abs(rho_tl - rho0)


def make_grid():
    """Create the regular grid used only for smooth visualization."""
    (xmin, xmax), (ymin, ymax), (zmin, zmax) = MODEL_LIMITS
    nx, ny, nz = GRID_SHAPE
    x = np.linspace(xmin, xmax, nx)
    y = np.linspace(ymin, ymax, ny)
    z = np.linspace(zmin, zmax, nz)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    points = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    spacing = (x[1] - x[0], y[1] - y[0], z[1] - z[0])
    origin = np.array([x[0], y[0], z[0]])
    return X, Y, Z, points, spacing, origin


def interpolate_volume(centers, values, grid):
    """Interpolate element-center values to a regular 3D volume."""
    X, Y, Z, grid_points, _, _ = grid
    V = griddata(centers, values, grid_points, method="linear", fill_value=0)
    V = V.reshape(GRID_SHAPE)

    # Slight smoothing removes interpolation speckles while preserving the front shape.
    V = gaussian_filter(V, sigma=0.72)

    # Remove a thin boundary layer to avoid artificial patches on model walls.
    V[X < 0.04] = 0
    V[X > 1.96] = 0
    V[Y < 0.04] = 0
    V[Y > 1.96] = 0
    V[Z < -0.96] = 0
    V[Z > -0.02] = 0
    return V


def isosurface_levels(volume):
    """Choose relative levels so weak early-time anomalies remain visible."""
    vmax = float(np.nanmax(volume))
    if vmax <= 0:
        return []
    fractions = [0.12, 0.22, 0.36, 0.55, 0.72]
    return sorted({max(0.08, f * vmax) for f in fractions if f * vmax < vmax})


def add_isosurfaces(ax, volume, spacing, origin):
    """Add nested semi-transparent isosurfaces to a 3D axis."""
    cmap_norm = colors.Normalize(vmin=0, vmax=COLOR_LIMIT)
    vmax = max(float(np.nanmax(volume)), 1e-12)
    for level in isosurface_levels(volume):
        verts, faces, _, _ = marching_cubes(
            volume, level=level, spacing=spacing, step_size=1
        )
        verts = verts + origin
        alpha = 0.18 + 0.50 * level / vmax
        poly = Poly3DCollection(verts[faces], linewidths=0.0, alpha=alpha)
        poly.set_facecolor(COLORMAP(cmap_norm(level)))
        ax.add_collection3d(poly)


def draw_model_box(ax):
    """Draw the transparent 2 x 2 x 1 m model frame."""
    corners = np.array(
        [[x, y, z] for x in [0, 2] for y in [0, 2] for z in [-1, 0]]
    )
    edges = [
        (0, 1),
        (0, 2),
        (0, 4),
        (3, 1),
        (3, 2),
        (3, 7),
        (5, 1),
        (5, 4),
        (5, 7),
        (6, 2),
        (6, 4),
        (6, 7),
    ]
    for a, b in edges:
        ax.plot(*zip(corners[a], corners[b]), color="0.48", lw=0.85, alpha=0.8)


def style_axis(ax):
    """Set the camera, bounds, grid, and labels to match the reference style."""
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 2)
    ax.set_zlim(-1, 0)
    ax.set_xlabel("X(m)", labelpad=8)
    ax.set_ylabel("Y(m)", labelpad=8)
    ax.set_zlabel("Z(m)", labelpad=8)
    ax.set_box_aspect((2.0, 2.0, 0.78))
    ax.view_init(elev=18, azim=-126)
    ax.grid(True, color="0.86", linewidth=0.6)
    ax.xaxis.pane.set_facecolor((1, 1, 1, 0.0))
    ax.yaxis.pane.set_facecolor((1, 1, 1, 0.0))
    ax.zaxis.pane.set_facecolor((1, 1, 1, 0.0))


def plot_single(volume, time_label, outfile, font_props, grid):
    """Save one full-size 3D resistivity-difference figure."""
    _, _, _, _, spacing, origin = grid
    fig = plt.figure(figsize=(14.5, 7.8), facecolor=(0.94, 0.94, 0.94))
    ax = fig.add_subplot(111, projection="3d")
    ax.set_facecolor((0.94, 0.94, 0.94))
    add_isosurfaces(ax, volume, spacing, origin)
    draw_model_box(ax)
    ax.scatter([1.0], [1.0], [-0.16], marker="+", c="k", s=48, linewidths=1.3)
    style_axis(ax)
    ax.set_title(
        f"注浆 {time_label} min 前后电阻率差异",
        pad=20,
        fontsize=12,
        fontproperties=font_props,
    )
    add_colorbar(fig, ax, font_props)
    fig.savefig(outfile, dpi=230, bbox_inches="tight")
    plt.close(fig)


def add_colorbar(fig, axes, font_props):
    """Add the common |Delta rho| colorbar."""
    norm = colors.Normalize(vmin=0, vmax=COLOR_LIMIT)
    sm = cm.ScalarMappable(norm=norm, cmap=COLORMAP)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=axes, shrink=0.70, pad=0.015)
    cbar.set_label("|Δρ| (Ω·m)", fontproperties=font_props)
    for text in cbar.ax.get_yticklabels():
        text.set_fontproperties(font_props)


def main():
    font_props = setup_font()
    centers, dsigma, sigma0, times = load_result(RESULT_FILE)
    abs_drho = conductivity_to_abs_resistivity_change(dsigma, sigma0)
    grid = make_grid()
    _, _, _, _, spacing, origin = grid

    volumes = {}
    for t in times:
        volumes[t] = interpolate_volume(centers, abs_drho[t - 1], grid)

    # Save four separate figures.
    single_files = []
    for t in times:
        start = 5 * (t - 2)
        end = 5 * (t - 1)
        outfile = BASE_DIR / f"front_locked_resistivity_3d_like_reference_{start}_{end}min.png"
        plot_single(volumes[t], f"{start} - {end}", outfile, font_props, grid)
        single_files.append(outfile)

    # Save the four-panel summary.
    fig = plt.figure(
        figsize=(18.2, 8.2), facecolor=(0.94, 0.94, 0.94), constrained_layout=True
    )
    axes = []
    for j, t in enumerate(times):
        start = 5 * (t - 2)
        end = 5 * (t - 1)
        ax = fig.add_subplot(1, len(times), j + 1, projection="3d")
        axes.append(ax)
        ax.set_facecolor((0.94, 0.94, 0.94))
        add_isosurfaces(ax, volumes[t], spacing, origin)
        draw_model_box(ax)
        ax.scatter([1.0], [1.0], [-0.16], marker="+", c="k", s=34, linewidths=1.2)
        style_axis(ax)
        ax.set_title(f"{start}-{end} min", fontsize=11, fontproperties=font_props)
    fig.suptitle(
        "三维电阻率反演结果：前后电阻率差异 |Δρ|",
        fontsize=14,
        fontproperties=font_props,
    )
    add_colorbar(fig, axes, font_props)
    fig.savefig(OUT_PANEL, dpi=230, bbox_inches="tight")
    plt.close(fig)

    print("Saved single figures:")
    for item in single_files:
        print(item)
    print("Saved panel figure:")
    print(OUT_PANEL)


if __name__ == "__main__":
    main()
