"""ParaView (pvbatch) field figures for a cavity case — headless/offscreen.

    PYTHONPATH=/opt/paraviewopenfoam510/lib/python3.10/site-packages \
    LD_LIBRARY_PATH=/opt/paraviewopenfoam510/lib:$LD_LIBRARY_PATH \
    /opt/paraviewopenfoam510/bin/pvbatch postprocess/paraview_figs.py <case.foam> <outdir> [--panel]

Works on the z=0.05 mid-plane slice (the slab is one cell thick) so isotherm
contours and streamlines are coplanar with the view and not occluded by the
3D front face. Produces, at the latest time:
  pv_<case>_isotherms.png    T + 20 isotherm lines (cf. De Vahl Davis Fig.7)
  pv_<case>_streamlines.png  |U| + primary-vortex streamlines

With --panel: drops the colour bar and stamps a "Ra = ..." label in the corner,
writing pv_<case>_isotherms_panel.png / pv_<case>_streamlines_panel.png — these
are the tiles stitched by postprocess/panel.py into the multi-Ra comparison.
"""
import os
import re
import sys

from paraview.simple import *  # noqa: F401,F403

paraview.simple._DisableFirstRenderCameraReset()

args = [a for a in sys.argv[1:] if not a.startswith("--")]
panel = "--panel" in sys.argv
foam = args[0]
outdir = args[1]
tag = os.path.splitext(os.path.basename(foam))[0]
os.makedirs(outdir, exist_ok=True)

# Ra label from the case tag (Ra1e6 -> "10^6"; GCI grids fall back to the tag).
m = re.search(r"1e(\d+)", tag)
ra_label = f"Ra = 10$^{m.group(1)}$" if m else tag
ra_label_pv = f"Ra = 1e{m.group(1)}" if m else tag      # pvbatch Text: no mathtext

reader = OpenFOAMReader(FileName=foam)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['T', 'U', 'p_rgh']
reader.UpdatePipeline()
tvals = list(reader.TimestepValues)
tlast = float(tvals[-1]) if tvals else 0.0

c2p = CellDatatoPointData(Input=reader)
sl = Slice(Input=c2p)
sl.SliceType = 'Plane'
sl.SliceType.Origin = [0.5, 0.5, 0.05]
sl.SliceType.Normal = [0.0, 0.0, 1.0]
UpdatePipeline(time=tlast, proxy=sl)

view = CreateView('RenderView')
view.ViewSize = [1000, 1000]
view.UseColorPaletteForBackground = 0
view.Background = [1, 1, 1]
view.OrientationAxesVisibility = 0
view.CameraParallelProjection = 1

suffix = "_panel" if panel else ""


def camera_2d():
    view.CameraPosition = [0.5, 0.5, 5]
    view.CameraFocalPoint = [0.5, 0.5, 0]
    view.CameraViewUp = [0, 1, 0]
    view.CameraParallelScale = 0.52


def add_label():
    if not panel:
        return None
    txt = Text()
    txt.Text = ra_label_pv
    td = Show(txt, view)
    td.WindowLocation = 'Upper Left Corner'
    td.Color = [0, 0, 0]
    td.FontSize = 22
    td.Bold = 1
    return txt


# ---- Figure 1: temperature + isotherms --------------------------------
disp = Show(sl, view)
ColorBy(disp, ('POINTS', 'T'))
tlut = GetColorTransferFunction('T')
tlut.ApplyPreset('Cool to Warm', True)
tlut.RescaleTransferFunction(295.0, 305.0)        # fixed across all Ra
disp.SetScalarBarVisibility(view, not panel)
if not panel:
    bar = GetScalarBar(tlut, view)
    bar.Title = 'T [K]'; bar.ComponentTitle = ''

contour = Contour(Input=sl)
contour.ContourBy = ['POINTS', 'T']
contour.Isosurfaces = [295.0 + 10.0 * (i + 0.5) / 20 for i in range(20)]
cdisp = Show(contour, view)
ColorBy(cdisp, None)
cdisp.AmbientColor = [0, 0, 0]
cdisp.DiffuseColor = [0, 0, 0]
cdisp.LineWidth = 1.3

lbl = add_label()
camera_2d()
Render(view)
SaveScreenshot(os.path.join(outdir, f'pv_{tag}_isotherms{suffix}.png'),
               view, ImageResolution=[1000, 1000])

# ---- Figure 2: velocity magnitude + streamlines -----------------------
Hide(contour, view)
disp.SetScalarBarVisibility(view, False)        # drop the T bar
ColorBy(disp, ('POINTS', 'U', 'Magnitude'))
ulut = GetColorTransferFunction('U')
ulut.ApplyPreset('Rainbow Uniform', True)
_uarr = sl.GetPointDataInformation().GetArray('U')
_urng = _uarr.GetComponentRange(-1)             # -1 = vector magnitude
ulut.RescaleTransferFunction(_urng[0], _urng[1])
disp.SetScalarBarVisibility(view, not panel)
if not panel:
    ubar = GetScalarBar(ulut, view)
    ubar.Title = '|U| [m/s]'; ubar.ComponentTitle = ''

stream = StreamTracer(Input=c2p, SeedType='Line')
stream.Vectors = ['POINTS', 'U']
stream.IntegrationDirection = 'BOTH'
stream.MaximumStreamlineLength = 12.0
stream.SeedType.Point1 = [0.06, 0.06, 0.05]
stream.SeedType.Point2 = [0.94, 0.94, 0.05]
stream.SeedType.Resolution = 70
sdisp = Show(stream, view)
sdisp.ColorArrayName = ['POINTS', '']           # solid color (no scalar coloring)
sdisp.AmbientColor = [0, 0, 0]
sdisp.DiffuseColor = [0, 0, 0]
sdisp.LineWidth = 0.8

camera_2d()
Render(view)
SaveScreenshot(os.path.join(outdir, f'pv_{tag}_streamlines{suffix}.png'),
               view, ImageResolution=[1000, 1000])

print(f"wrote pv_{tag}_isotherms{suffix}.png and pv_{tag}_streamlines{suffix}.png to {outdir}")
