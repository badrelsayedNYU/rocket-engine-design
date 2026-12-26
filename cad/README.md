# Chamber and nozzle CAD concept (in progress)

**Concept, not for manufacture.** A SolidWorks model of the thrust chamber and nozzle of the README example
engine (LOX/CH4, 100 kN vacuum thrust, 10 MPa), with a simple regenerative-cooling layout. It shows that the
sized contour and wall build-up can be drawn as solid parts. It has not been through thermal or structural
analysis, and the injector, feed lines and mounts are not modelled.

<p>
  <img src="engine_concept_iso.png" width="32%" alt="Chamber and nozzle concept: grey jacket with a manifold ring at each end, copper liner visible at the injector end">
  <img src="engine_concept_cutaway.png" width="32%" alt="The same concept cut in half: copper liner inside the grey jacket, hollow manifold rings at both ends">
  <img src="engine_concept_drawing.png" width="32%" alt="A2 drawing: section through liner and jacket, liner with dimensions, and end view showing the coolant channels">
</p>

*Concept model built from the sizing code: 85.06 mm throat, 307.92 mm exit, 650.96 mm long, 135 coolant channels.*

## What is drawn

| Item | Value | Source |
|---|---|---|
| Throat / exit / chamber diameter | 85.06 / 307.92 / 170.11 mm | `design_engine` |
| Length, injector face to exit | 650.96 mm (318.27 mm chamber, 332.69 mm nozzle) | `design_engine` |
| Coolant channels | 135, each 3.02 mm deep and half the pitch wide (1.01 mm at the throat, 3.61 mm at the exit) | `size_hardware` |
| Hot wall | 0.70 mm at the throat, 1.15 mm at the exit | `size_hardware` |
| Jacket | 1.01 to 3.44 mm, coolant at 15 MPa | `size_hardware` |
| Liner | GRCop-84, 8.756 g/cm³, 8.02 kg | density: NASA/TM-2005-213566 |
| Jacket with both manifold rings | INCONEL 718, 8.19 g/cm³, 10.96 kg | density: Special Metals bulletin |

- The liner and jacket come from the same arrays the 3D viewer uses, so the CAD and the code cannot drift apart.
- Methane enters the ring at the nozzle exit, runs up the channels and leaves through the ring at the injector end.
- The manifold rings are **drawn, not sized**: a square bore with the area of the 32.8 mm manifold tube and a 3 mm wall.
- Channels stop 4 mm short of each end, and each ring opens onto them through a slot in the jacket.
- Check: the liner volume in SolidWorks (8.015 kg) matches the volume integrated from the contour (7.996 kg) within 0.3 %. Liner and jacket show 0 interferences.

## Files

- [`engine_concept_drawing.pdf`](engine_concept_drawing.pdf): A2 drawing at 2:5 (1:2.5), dimensions in mm.
- `stl/Liner.STL`, `stl/Jacket.STL`: meshes for viewing, in mm. They are coarse: the liner mesh encloses 4 % more volume than the solid, so take masses from the table above.
- `gen_concept.py`: writes the two SolidWorks macros from `design_engine` and `size_hardware`.
- `macros/lib.bas`, `macros/run_sw.ps1`: macro library and runner (Windows, SolidWorks 2027).

Native SolidWorks files are kept off the repository. To rebuild them:

```
python cad/gen_concept.py
powershell -File cad/macros/run_sw.ps1 concept
powershell -File cad/macros/run_sw.ps1 drawing
```
