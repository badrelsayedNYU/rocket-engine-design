"""Writes the SolidWorks macros for the chamber and nozzle concept of the README example engine (LOX/CH4, 100 kN, 10 MPa).

CONCEPT, NOT FOR MANUFACTURE. The contour and the wall build-up (hot wall, channels, lands, jacket) are the numbers
design_engine and size_hardware give; the manifold rings are drawn, not sized. Two models are built from one description:
the full engine, and a 180 degree half whose flat face is the section used in the drawing. SI, drawn in mm.
Run: python cad/gen_concept.py, then cad/macros/run_sw.ps1 concept and cad/macros/run_sw.ps1 drawing (Windows, SolidWorks).
"""
import json, os
from math import pi, sqrt
from pathlib import Path

import numpy as np

from engine_design import EngineRequirements, design_engine
from engine_design.hardware import size_hardware

H = Path(__file__).resolve().parent
GRCOP84, IN718 = 8.756, 8.19          # g/cm3: GRCop-84 (NASA/TM-2005-213566), INCONEL 718 (Special Metals bulletin)
SIDE = os.environ.get('CONCEPT_SIDE', '*Front')   # standard view that looks at the flat face of the half model
MAN_WALL = 3.0                         # manifold ring wall, mm: drawn, not sized

design = design_engine(EngineRequirements(propellants="LOX/CH4", thrust_N=100e3, thrust_condition="vacuum", p_c_Pa=10e6))
hw = size_hardware(design); w = hw.wall; g = design.geometry
x = w.x_m*1e3; y = -x                                                   # sketch y runs from the nozzle exit (negative) to the injector end
gas, floor, land, outer = (a*1e3 for a in (w.r_gas_m, w.r_channel_m, w.r_jacket_m, w.r_outer_m))
joints = np.cumsum([0]+[len(s.x_m)-1 for s in g.segments])              # contour segments share their end points
assert joints[-1] == len(x)-1 and abs(x[joints[4]]) < 1e-9             # the throat is a joint, so it becomes an edge to dimension
n = w.n_channels; pitch = 2*pi/n; share = w.channel_width_m[0]/(w.channel_width_m[0]+w.land_width_m[0])


def pieces(r, ia=0, ib=None, back=False):
    """Sketch strings for one curve between samples ia and ib: a line on the cylinder, splines elsewhere."""
    ib = len(x)-1 if ib is None else ib; out = []
    for k, s in enumerate(g.segments):
        lo, hi = max(joints[k], ia), min(joints[k+1], ib)
        if hi <= lo: continue
        i = [lo, hi] if s.name == 'cylinder' else sorted(set(np.linspace(lo, hi, 25 if 'bell' in s.name else 9).round().astype(int)))
        if back: i = i[::-1]
        out.append(('L ' if len(i) == 2 else 'S ') + ' '.join(f'{r[j]:.4f} {y[j]:.4f}' for j in i))
    return out[::-1] if back else out


def line(*pts): return 'L ' + ' '.join(f'{a:.4f} {b:.4f}' for a, b in pts)
def loop(inner, outer_, ia=0, ib=None):
    ib = len(x)-1 if ib is None else ib
    return pieces(inner, ia, ib) + [line((inner[ib], y[ib]), (outer_[ib], y[ib]))] + pieces(outer_, ia, ib, back=True) + [line((outer_[ia], y[ia]), (inner[ia], y[ia]))]
def revolve(strings, ang, cut, what): return ['SkOpen m'] + [f'Draw m, "{s}"' for s in strings] + [f'RevEnd m, {ang:.14f}, {cut}, "{what}"']


ia, ib = int(np.searchsorted(x, x[0]+4)), int(np.searchsorted(x, x[-1]-4))-1    # channels stop 4 mm short of each end
side = sqrt(pi/4)*hw.feed.fuel_manifold_tube_d_m*1e3                            # square manifold bore with the area of the sized tube
rings = {'inlet': y[-1]+6, 'outlet': y[0]-6-side-2*MAN_WALL}                     # coolant enters at the nozzle exit and leaves at the injector end
at = lambda r, yy: float(np.interp(-yy, x, r))


def liner(ang, count, flip):
    b = revolve(loop(gas, land), ang, False, 'liner')
    b += revolve(loop(floor, land+0.5, ia, ib), pitch*share, True, 'channel') + [f'Pat m, {count}, {pitch:.10f}, {flip}']       # the half model patterns back into its own 180 degrees
    return b


def jacket(ang):
    b = revolve(loop(land, outer), ang, False, 'jacket')
    for name, y1 in rings.items():
        y2 = y1+side+2*MAN_WALL; span = (-x >= y1) & (-x <= y2); R = outer[span].max()+side+MAN_WALL; t = MAN_WALL
        a1, a2 = at(outer, y1)-0.3, at(outer, y2)-0.3
        b += revolve([line((a1, y1), (R, y1), (R, y2), (a2, y2), (a2, y2-t), (R-t, y2-t), (R-t, y1+t), (a1, y1+t), (a1, y1))], ang, False, name+' manifold')
        b += revolve([line((land[span].min()-0.2, y1+t+2), (outer[span].max()+0.5, y1+t+2), (outer[span].max()+0.5, y2-t-2), (land[span].min()-0.2, y2-t-2), (land[span].min()-0.2, y1+t+2))], ang, True, name+' slot')
    return b


def part(name, body, rho, col, mat): return [f"' {name}", 'Set m = NP()'] + body + [f'Done m, "{name}", {rho}, {col[0]}, {col[1]}, {col[2]}, "{mat}"']


COPPER, STEEL = (184, 115, 51), (150, 155, 160)
body = []
for tag, ang, count in (('', 2*pi, n), ('_half', pi, n//2)):
    body += part('Liner'+tag, liner(ang, count, tag != ''), GRCOP84, COPPER, f'GRCop-84, {GRCOP84} g/cm3')
    body += part('Jacket'+tag, jacket(ang), IN718, STEEL, f'INCONEL 718, {IN718} g/cm3')
body += ['Set a = Asm("Engine_Concept", "Liner", "Jacket")', 'Shot a, "*Isometric", 7, "concept_iso", 0', 'Shot a, "*Front", 1, "concept_side", 1.5707963', 'sw.CloseDoc a.GetTitle',
         'Set a = Asm("Engine_Concept_section", "Liner_half", "Jacket_half")', f'Shot a, "{SIDE}", {1 if SIDE == "*Front" else 2}, "concept_section", 1.5707963',
         'Shot a, "*Isometric", 7, "concept_section_iso", 0', 'Shot a, "*Front", 1, "concept_half_front", 1.5707963', 'Shot a, "*Back", 2, "concept_half_back", 1.5707963']
LIB = (H/'macros'/'lib.bas').read_text().replace('@W@', str(H))
main = lambda lines, end: 'Sub main()\nOn Error GoTo fail\nSet sw = Application.SldWorks\nDim m As Object, a As Object\n' + '\n'.join(lines) + f'\nLG "{end} done"\nExit Sub\nfail:\nLG "ERROR " & Err.Number & " " & Err.Description\nEnd Sub\n'
write = lambda f, text: open(H/'macros'/f, 'w', newline='\r\n', encoding='ascii').write(text)
write('concept.swb', LIB + main(body, 'concept'))

# drawing: A2, the half liner carries the dimensions (its circular edges sit at the contour joints), the half assembly shows the wall
ti = w.throat_index; C = lambda j: f'C 0 {y[j]:.4f} 0 {gas[j]:.4f}'
dims = ';'.join([f'S,H,{C(0)},{C(len(x)-1)}', f'S,H,{C(0)},{C(ti)}', f'S,H,{C(ti)},{C(len(x)-1)}', f'E,D,{C(len(x)-1)},', f'E,D,{C(ti)},', f'E,D,{C(0)},'])
notes = ['CONCEPT, NOT FOR MANUFACTURE', 'Thrust chamber and nozzle, LOX/CH4, 100 kN vacuum thrust, 10 MPa',
         'Top: section through liner and jacket. Bottom: liner alone, dimensions in mm',
         f'Liner: GRCop-84, {GRCOP84} g/cm3. Jacket: INCONEL 718, {IN718} g/cm3',
         f'{n} milled coolant channels, {w.channel_height_m*1e3:.2f} mm deep, each {share*100:.0f}% of the pitch',
         f'Channel width {w.channel_width_m[ti]*1e3:.2f} mm at the throat, {w.channel_width_m[-1]*1e3:.2f} mm at the exit',
         f'Hot wall {w.hot_wall_m[ti]*1e3:.2f} mm at the throat, {w.hot_wall_m[-1]*1e3:.2f} mm at the exit',
         f'Jacket {w.jacket_m.min()*1e3:.2f} to {w.jacket_m.max()*1e3:.2f} mm, coolant at {w.coolant_p_Pa/1e6:.0f} MPa',
         'Methane enters the ring at the nozzle exit and leaves at the injector end',
         f'Manifold rings are drawn with the bore area of a {hw.feed.fuel_manifold_tube_d_m*1e3:.1f} mm tube, not sized',
         'Injector, feed lines and mounts are not part of this model']
half = lambda p: f'W & "\\native\\{p}"'
draw = ['Dim pd As Object, ax As Object, v As Object, ve As Object, vs As Object, b As Variant, e As Long, wn As Long',
        f'Set pd = sw.OpenDoc6({half("Liner_half.SLDPRT")}, 1, 1, "", e, wn)', f'Set ax = sw.OpenDoc6({half("Engine_Concept_section.SLDASM")}, 2, 1, "", e, wn)',
        'Set dr = sw.NewDocument(DRT, 9, 0, 0)', 'dr.Extension.SetUserPreferenceInteger 263, 0, 5',
        'dr.SetupSheet5 dr.GetCurrentSheet.GetName, 9, 12, 2, 5, False, FMT, 0.594, 0.42, "Default", True', 'vsc = 0.4: xmax = 0.566',
        f'Set vs = View({half("Engine_Concept_section.SLDASM")}, "{SIDE}", 0.19, 0.315, 1.5707963267949, 2)',
        f'Set v = View({half("Liner_half.SLDPRT")}, "{SIDE}", 0.19, 0.15, 1.5707963267949, 2)',
        f'Set ve = View({half("Liner_half.SLDPRT")}, "*Top", 0.46, 0.2, 0, 2)', 'dr.ForceRebuild3 False',
        'b = pd.GetBodies2(0, True)', f'Dims v, ve, b, "{dims}"', 'b = Empty', f'Note "{"~".join(notes)}", 0.395, 0.405',
        'dr.GetCurrentSheet.SetScale 2, 5, False, False',   # after the views: SolidWorks rescales the sheet when the first view goes in
        'dr.ForceRebuild3 False', 'dr.ViewZoomtofit2',
        'dr.Extension.SaveAs3 W & "\\native\\Engine_Concept.SLDDRW", 0, 1, Nothing, Nothing, e, wn', 'dr.Extension.SaveAs3 W & "\\engine_concept_drawing.pdf", 0, 1, Nothing, Nothing, e, wn',
        'dr.Extension.SaveAs3 W & "\\out\\engine_concept_drawing.png", 0, 1, Nothing, Nothing, e, wn', 'LG "drawing err=" & e']
write('drawing.swb', LIB + main(draw, 'drawing'))
os.makedirs(H/'native', exist_ok=True); os.makedirs(H/'stl', exist_ok=True)
json.dump({'D_t_mm': g.D_t_m*1e3, 'D_e_mm': g.D_e_m*1e3, 'D_c_mm': g.D_c_m*1e3, 'length_mm': x[-1]-x[0], 'channels': n, 'channel_height_mm': w.channel_height_m*1e3,
           'channel_width_throat_mm': w.channel_width_m[ti]*1e3, 'hot_wall_throat_mm': w.hot_wall_m[ti]*1e3, 'hot_wall_exit_mm': w.hot_wall_m[-1]*1e3,
           'GRCop84_g_cm3': GRCOP84, 'IN718_g_cm3': IN718}, open(H/'out'/'concept.json', 'w'), indent=1)
# self-check: revolve volumes by Pappus from the same curves, to compare with the SolidWorks masses
ring = lambda a, b_: float(np.trapezoid(pi*(b_**2-a**2), x))/1e3
ch = float(np.trapezoid(pi*((land[ia:ib+1])**2-floor[ia:ib+1]**2)*share, x[ia:ib+1]))/1e3
print(f'{n} channels, length {x[-1]-x[0]:.2f} mm, throat {2*gas[ti]:.2f} mm, exit {2*gas[-1]:.2f} mm')
print(f'expected liner {(ring(gas, land)-ch)*GRCOP84/1e3:.3f} kg, jacket shell {ring(land, outer)*IN718/1e3:.3f} kg (rings extra)')
