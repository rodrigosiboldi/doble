# Doble

A design for AR glasses that close into VR: one hollow lens per eye, 98° of view, about 60 grams on paper. **Nothing has been built.** Everything here is computed.

**[See it live](https://rodrigosiboldi.com/doble)**

`site/` is the interactive page. Serve it with any static server, for example `python -m http.server -d site`.

## Check the results

Python 3.12 with numpy and scipy. Run from `optics/`. Code comments are in Spanish.

| What | Command | Result |
|---|---|---|
| Sharpness of the projector lens, separate ray tracer | `python calculo/verificar.py` | 1.7 µm typical blur, 6.2 µm worst, on 3 µm pixels |
| Manufacturing errors and temperature | `python calculo/tolerancia.py` | still 1.7 to 1.8 µm with ±5 µm errors |
| Contrast and stray polarisation | `python calculo/polar.py 27,55,16 calculo/espejo2.json 16` | 24:1 typical, 10:1 worst |
| View of the world through the lens | `python calculo/domo_real.py` | up to 0.07 dioptres and 1° of shift |
| Are the curves really the point? | `python calculo/paralelas.py` | flat or identical curves blur the edge; concentric spheres are nearly as good as this design |

## What is known to be weak

- The holographic film is modelled as an ideal grating. Real scatter, noise and shrinkage are not included.
- Only the strongest stray reflections were traced.
- Most of the weight is estimated from similar parts.
- The core idea is not new. See Meta's US 10,989,928 B2 and NVIDIA's 2017 see-through screen prototype.

Made by Rodrigo Siboldi directing AI agents. Found a mistake? rodrisiboldi@gmail.com

All rights reserved: you can read, run and quote it. To use it, ask first. See [LICENSE.md](LICENSE.md).
