# MS XaoS 3.2.1

What has changed since
[2.14](https://github.com/michele-summo/ms-xaos/releases/tag/v2.14). Versions
2.15 to 3.2 were never released on their own, so what they brought is here
too. The notes of 2.14 list those of the releases before it, and the
[guide](https://github.com/michele-summo/ms-xaos/blob/v3.2.1/doc/ms-xaos-guide.md)
says what each thing does and why it was made that way.

## Layers

**View → Layers** opens a panel that floats over the picture, with up to
sixteen layers. A layer colours the same orbits another way, at no further
calculation, or has a calculation of its own: its formula, iterations, bailout,
plane and seed. Each has an opacity and one of nineteen blendings, or moves the
palette of another layer up or down by its brightness.

A second palette, of opacities, makes parts of a layer transparent. The
background can be left out, and PNG and WebP images keep the transparency.
**Colors as light** keeps what goes over white or under black until the end,
with exposure, contrast and saturation.

## Orbit traps

Two new colouring modes, inside and outside, colour a point by what its orbit
does near a shape: a point, a line, a cross, a ring, a square or a diamond; or
near a picture, transparency included. The picture can be an SVG, drawn at as
many pixels as asked for. A position keeps a copy of it beside it, or holds it.

## Edges

**Edges**, under Incoloring mode and Outcoloring mode, draws only the lines
where the colours of that side change, as thick as asked for. They are told by
how far along the palette the colour is, and **Insensitivity to palette
change** says how much of it there is from one line to the next. The thickness
is that in a picture 1920 pixels long, and in proportion at any other size: a
render at 4K looks as the one in Full HD does.

## Fast Julia mode in its own window

It was drawn in a corner of the picture, and so ended up in what was saved. It
is now a window beside it, with the Julia set of the point under the pointer,
user formulas included.

## Renders and images

* **Adaptive antialiasing**, in the render dialogs and with `-adaptiveaa`: up
  to 16, 64 or 256 samples, only in the pixels that need them.
* **Lossless WebP**, in Save as, in the render dialogs and with
  `-renderformat webp`.
* Positions and animations carry the date they were written on.

## Gone

The filters that worked on the finished picture: 3D, starfield, stereogram,
interlacing, motion blur, emboss and the two edge detections. A file that uses
one still opens and is drawn without it; one with an edge filter gets edges of
one pixel.

## Put right

* A position that does not name its iterations was saved with 170, and opened
  with 100.
* Old positions with true colour, mode 10 at the time, opened with another
  mode. And with a smooth mode outside, true colour inside was a single colour.
* XaoS-quad worked out part of the colouring at 64 bits; it now keeps its own
  113 throughout.
* On Apple Silicon a picture could differ in the last bit of its calculations
  from the same one elsewhere, because the compiler joined two operations.

## Translations and the guide

Every new text is translated into German, Spanish, French, Italian, Portuguese
and Russian, and so is the guide.

## Compatibility

* Positions saved by 2.14 open, and draw as they did but for what is under
  *Gone* and *Put right*.
* Those saved by 3.2.1 open in 2.14 unless they use something new: layers,
  traps, edges, transparency or colours as light.
* The download for Windows holds XaoS.exe and XaoS-quad.exe; the one for macOS
  holds the ordinary build alone.
