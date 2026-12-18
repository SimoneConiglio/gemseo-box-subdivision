<!--
 Copyright 2026 Simone Coniglio

 This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
 International License. To view a copy of this license, visit
 http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative
 Commons, PO Box 1866, Mountain View, CA 94042, USA.
-->

# Box subdivision: talk material

This folder holds the material of a talk on the box-subdivision outer
approximation of gemseo-box-subdivision. It is not part of the package.

| path | contents |
|------|----------|
| `presentation/index.html` | a 14-slide deck for a ten-minute talk, with its animations |
| `presentation/one-pager.html` | the method on a single slide, its animations as looping GIFs |
| `presentation/one-pager.pptx` | the same slide for PowerPoint, the GIFs playing in the slide show; built by `presentation/one-pager-pptx.js` |
| `video/box_subdivision.mp4` | the narrated video, 27 minutes, 1080p |

## Presenting

Open `talk/presentation/index.html` in
a browser; the slides need the `presentation/media/` folder beside them.

| key | action |
|-----|--------|
| → ↓ space, or a click on the right | next slide |
| ← ↑, or a click on the left third | previous slide |
| F | full screen |
| N | speaker notes |

The animation of a slide plays, looping, while the slide is shown. The fonts
come from Google Fonts; offline, the slides fall back to Georgia and Arial.

## Sources

The video and the animations are drawn with Manim by `docs/video.py`, whose
docstring says how to render them; the script comes with pull request #50.
