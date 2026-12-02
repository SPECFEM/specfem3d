# /// script
# requires-python = ">=3.9"
# dependencies = [
#     "numpy",
#     "matplotlib",
# ]
# ///
#
# plots the alpha, beta and rho prime kernels of both configurations
# on the vertical x-z slice through source and receiver
#
# usage: python plot_kernels.py     (needs numpy and matplotlib)
#    or: uv run plot_kernels.py
#
# reads OUTPUT_FILES.source_in_fluid/ and OUTPUT_FILES.source_in_solid/
# (written by run_this_example_kernel.sh) and writes kernels.png
#
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CONFIGURATIONS = ["source_in_fluid", "source_in_solid"]

# kernel names: (fluid, solid); beta is zero in the fluid
KERNELS = [
    (r"$K_\alpha$", "alpha_acoustic_kernel", "alpha_kernel"),
    (r"$K_\beta$", None, "beta_kernel"),
    (r"$K_{\rho'}$", "rhop_acoustic_kernel", "rhop_kernel"),
]

NGLL = 5
CLIP_PERCENTILE = 99.0
OUTPUT = "kernels.png"


def read_fortran_record(filename, dtype="<f4"):
    """reads a single-record Fortran unformatted file"""
    raw = np.fromfile(filename, dtype=np.uint8)
    nbytes = raw[:4].view("<i4")[0]
    return raw[4:4 + nbytes].view(dtype)


def read_slices(directory):
    """reads GLL point coordinates, vs and kernels of all slices in directory"""
    slices = []
    iproc = 0
    while os.path.exists(os.path.join(directory, "proc%06d_ibool.bin" % iproc)):
        prefix = os.path.join(directory, "proc%06d_" % iproc)
        ibool = read_fortran_record(prefix + "ibool.bin", "<i4")
        nspec = ibool.size // NGLL**3
        # Fortran order (i,j,k,ispec) -> [ispec,k,j,i]
        ibool = ibool.reshape(nspec, NGLL, NGLL, NGLL) - 1
        data = {c: read_fortran_record(prefix + c + ".bin")[ibool] for c in ("x", "y", "z")}
        data["vs"] = read_fortran_record(prefix + "vs.bin").reshape(nspec, NGLL, NGLL, NGLL)
        for _, fluid_name, solid_name in KERNELS:
            for name in (fluid_name, solid_name):
                if name is not None:
                    data[name] = read_fortran_record(prefix + name + ".bin").reshape(nspec, NGLL, NGLL, NGLL)
        slices.append(data)
        iproc += 1
    if not slices:
        raise SystemExit("no kernel files found in %s, please run ./run_this_example_kernel.sh first" % directory)
    return slices


def read_source_receiver(directory):
    """source and receiver (x,z) positions from the CMTSOLUTION and STATIONS files of a configuration"""
    values = {}
    for line in open(os.path.join(directory, "CMTSOLUTION")):
        if ":" in line:
            key, value = line.split(":", 1)
            values[key.strip()] = value.strip()
    source = (float(values["longorUTM"]), -1000.0 * float(values["depth"]))
    station = open(os.path.join(directory, "STATIONS")).readline().split()
    receiver = (float(station[3]), float(station[4]) - float(station[5]))
    y_plane = float(values["latorUTM"])
    return source, receiver, y_plane


def x_z_section(slices, y_target):
    """per-element GLL grids on the GLL plane closest to y = y_target"""
    y_all = np.unique(np.concatenate([np.round(s["y"], 3).ravel() for s in slices]))
    y_plane = y_all[np.argmin(np.abs(y_all - y_target))]
    section = []
    for s in slices:
        for ispec in range(s["x"].shape[0]):
            for j in range(NGLL):
                if np.all(np.abs(s["y"][ispec, :, j, :] - y_plane) < 1.0e-2):
                    section.append((s, ispec, j))
                    break
    return section, y_plane


def kernel_values(s, ispec, j, fluid_name, solid_name):
    fluid = np.all(s["vs"][ispec] == 0.0)
    name = fluid_name if fluid else solid_name
    if name is None:
        return np.zeros((NGLL, NGLL))
    return s[name][ispec, :, j, :]


def main():
    data = []
    for config in CONFIGURATIONS:
        directory = "OUTPUT_FILES." + config
        slices = read_slices(os.path.join(directory, "DATABASES_MPI"))
        source, receiver, y_source = read_source_receiver(directory)
        section, y_plane = x_z_section(slices, y_source)
        print("%s: x-z slice at y = %.2f m (GLL plane closest to the source)" % (config, y_plane))
        data.append((section, source, receiver))

    # one symmetric colour scale for all panels
    values = [np.abs(kernel_values(s, ispec, j, f, sname)).ravel()
              for section, _, _ in data for (s, ispec, j) in section for _, f, sname in KERNELS]
    vmax = np.percentile(np.concatenate(values), CLIP_PERCENTILE)
    print("colour scale: +/- %.3e s m^-3 (%.0fth percentile of |K|)" % (vmax, CLIP_PERCENTILE))

    # interface: top of the solid
    zs = [s["z"][ispec].max() for section, _, _ in data for (s, ispec, j) in section
          if not np.all(s["vs"][ispec] == 0.0)]
    z_interface = max(zs)

    x_all = [s["x"][ispec] for (s, ispec, j) in data[0][0]]
    z_all = [s["z"][ispec] for (s, ispec, j) in data[0][0]]
    xmin, xmax = min(a.min() for a in x_all), max(a.max() for a in x_all)
    zmin, zmax = min(a.min() for a in z_all), max(a.max() for a in z_all)

    # red-blue colour map with white at zero
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blue_white_red", ["#053061", "#2166ac", "#92c5de", "#ffffff", "#f4a582", "#b2182b", "#67001f"])

    plt.rcParams.update({"font.size": 9})
    fig, axes = plt.subplots(len(data), len(KERNELS), figsize=(8.0, 4.1), sharex=True, sharey=True,
                             facecolor="white", layout="constrained")
    for irow, (section, source, receiver) in enumerate(data):
        for icol, (title, fluid_name, solid_name) in enumerate(KERNELS):
            ax = axes[irow, icol]
            ax.set_facecolor("white")
            for s, ispec, j in section:
                image = ax.pcolormesh(s["x"][ispec, :, j, :], s["z"][ispec, :, j, :],
                                      kernel_values(s, ispec, j, fluid_name, solid_name),
                                      shading="gouraud", cmap=cmap, vmin=-vmax, vmax=vmax,
                                      rasterized=True)
            ax.axhline(z_interface, color="black", lw=0.6)
            ax.plot(*source, marker="*", ms=7, mfc="white", mec="black", mew=0.6, ls="none")
            ax.plot(*receiver, marker="v", ms=5, mfc="white", mec="black", mew=0.6, ls="none")
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(zmin, zmax)
            ax.set_aspect("equal")
            ax.set_xticks([0, 1000, 2000])
            ax.set_yticks([0, -1000, -2000])
            if irow == 0:
                ax.set_title(title)
            if irow == len(data) - 1:
                ax.set_xlabel("x (m)")
            if icol == 0:
                ax.set_ylabel("z (m)")
    colorbar = fig.colorbar(image, ax=axes, shrink=0.6, aspect=25, pad=0.02)
    colorbar.formatter.set_powerlimits((0, 0))
    colorbar.set_label(r"kernel (s m$^{-3}$)")
    fig.savefig(OUTPUT, dpi=170, facecolor="white")
    print("written: %s" % OUTPUT)


if __name__ == "__main__":
    main()
