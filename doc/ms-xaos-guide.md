# MS XaoS

A fork of [XaoS](https://github.com/xaos-project/XaoS) 4.3.3. Everything the
original does, it still does; this describes what has been added or changed,
and why. Version 3.2.1.

## Two binaries

`XaoS.exe` computes at 64 bits of mantissa, `XaoS-quad.exe` at 113. Both are
built from the same sources — the precision is a compile-time type, not a
setting — and the quad one calls itself **MS XaoS Quad** so the two are
distinguishable once running.

Quad zooms about fifteen orders of magnitude deeper. Rendering the same
position at 1e-18: the ordinary binary keeps 21% of its detail, the quad one
92%. It is not the default because `__float128` is emulated in software:
roughly eight times slower on the built-in formulas and fifteen on
user-defined ones.

A position saved by the quad binary carries `(precision 113)`. Opening it with
a narrower build says so and draws it anyway; opening it with a version that
does not know the command is refused, which is the intent — a picture computed
at 113 bits cannot be reproduced at 64, and failing to open is more honest than
drawing something else.

## Numbers in the dialogs

A field that asks for a number takes one written any way it can be read, 1e-18
as readily as 0.5. The single-field dialogs used a spin box, which keeps two
decimal places unless told otherwise, so 0.01 survived and 0.001 became
nothing — a Newton convergence of a millionth could not be entered at all.

What is shown back is the shortest text that reads as the very number held, so
a millionth of a millionth looks like 1e-18 rather than like
9.99999999999999999978e-19, which is what printing every digit the build
carries makes of a decimal a binary float cannot hold exactly. A coordinate
that needs all twenty-one digits still gets them: needing them is the same
thing as not reading back unchanged without them.

The exponent form is used from a thousand billion upwards and below a hundred
billionths, and plain decimal between — so twenty is twenty, a hundred
thousand million is written out, and 1e-8 is not. Left to itself the printing
would choose by comparing the exponent against the number of digits asked for,
which is no use when the digits are chosen for shortness: one digit is all it
takes to read back as twenty, and twenty came out as 2e+01.

## Saved positions

The view is written at the full precision of the build — 21 significant digits
ordinarily, 36 for quad. It used to be written with a digit count derived from
the zoom depth, which under-reported and capped at 17, so a deep position
reopened a fraction of a pixel from where it was saved. At a high iteration
count that is a visibly different picture.

Everything a position can hold now survives a save and load unchanged: all 169
shipped examples and 141 generated positions covering every formula, plane,
colouring mode and filter round-trip pixel for pixel.

Every position and animation file is dated, on the line after the header, in
ISO 8601 with the offset from UTC:

```
;Created: 2026-10-28T17:46:30+01:00
```

It is a comment, so every release opens the file as before; a script can sort
the files by it after a copy has given them all the same file date.

## WebP images

File → Save as → **WebP** saves the picture as a lossless WebP: the same pixels
as the PNG, in a smaller file. Unlike the PNG it does not carry the position,
so File → Open cannot reopen it. Render and Render Image have a **File format**
field to write the frames as WebP, and on the command line `-renderformat webp`
does the same.

WebP needs Qt's Image Formats module (the `qwebp` plugin); a build without it
says so instead of saving.

## Undo

Edit → **Undo** (`U`, or `Ctrl` `Z`) goes back one step and **Redo** (`Ctrl`
`Y` on Windows) forward again. A step is anything that changes the picture: a
command — a formula, a palette, a colouring mode, a dialog, a fixed zoom — a
press of the mouse with the zoom, pan or rotation it sets going, a selection
zoom, and the iterations set with the arrows. A command that changes nothing,
such as Recalculate, is not a step, and undo goes no further back than the
picture XaoS opened with, after the configuration and the command line. Each
step is kept as a saved position, so undo puts back everything a position
holds, as exactly as reopening it does; the last 256 are kept.

It went wrong in two ways. The mouse kept its step at the release, while the
zoom was still slowing down, so undo brought back a picture half way through
it; the step is now kept where the view comes to rest. And every command kept
a step, whether it changed anything or not, while undo went two back on the
understanding that it had kept the last one itself — after a Recalculate it
brought back the picture already on screen. A picture is now kept only where
it differs from the last one kept, and undo and redo move one step along
them. A new step after an undo cuts off what could have been redone, as in an
editor.

What moved on its own since the last step — the autopilot, a continuous
rotation — is kept as a step of its own when Undo is pressed, so that Redo
comes back to it.

Undo found one thing wrong with positions. Loading one with a built-in
palette after a custom palette left the custom palette marked as in use, so
the position was saved again as a custom palette: not what had been loaded,
and for undo not the step it had gone back to, which cost the redo. A
built-in palette now clears the mark, as a generated one always did.

## User formulas

**Reference.** Help → User formula reference lists every function, variable and
notation the formula language accepts, in a window that can be left open beside
the formula being written. It is grouped by what the functions are for, with the
special functions — `erf`, `gamma`, `lambertw` — in a section of their own,
since none of them is elementary and one does not reach for them by accident.
A fourth tab lists the numbers that appear as arguments and mean something
particular — which shape a trap measures against, which mirror the
kaleidoscope folds with — rather than burying them in the description of the
function that takes them. A fifth shows a picture of every tiling `randsctile`
takes, since forty-five numbers with a line of words each say little about the
shapes.

Fractal → User formula has a **Formula reference...** button beside OK, which
opens the window at the tab it was left at; the two **Tessellation...**
dialogs, of the inside and of the outside, have one that opens it at the
Tilings tab. The dialog waits while the window is used, so that a tiling can be
looked up in it, or a formula copied from it, before OK.

A sixth, **Utilities**, writes formulas instead of describing them. For now it
holds a random `poly`, from five fields:

| | |
| --- | --- |
| minimum and maximum length | m, the number of coefficients, drawn between the two; the degree is m − 1. Both are needed, as whole numbers from 1 to 254 — as long as `poly` goes, the parser taking 255 arguments to a call and `z` being one of them |
| minimum and maximum magnitude | the size of every coefficient, drawn evenly between the two. 0 and 1 when left empty; at most 1000000 |
| argument delta | in degrees, from 0 to 360. Empty, where it starts, leaves every argument free round the whole turn, and the formula is the one drawn before the field was there. Given a number, the first coefficient's argument still goes round the whole turn and every other is drawn evenly within that many degrees across, centred on the first's: at 0 every coefficient has the first's argument, at 30 they keep within 15 degrees of it either way. A formula of one coefficient has no other to keep near it |

Each coefficient is complex, `{re,im}`, with its argument drawn at random round
the whole turn, or near the first's as the delta says, and each part is written
to four significant figures of its magnitude, so that a range of 0.001 to 0.002
is not rounded away. There is no `c` in the formula. A user formula starts `z`
at the pixel in mandelbrot mode as well as in julia mode, so what it draws is
the polynomial's own filled Julia set, the same in both; `c` goes wherever it
is wanted, as in `poly(...) + c`.

Every change to a field draws a new formula, as does **Generate another**, and
**Copy** puts it on the clipboard for Fractal → User formula. While a length is
empty, or a field is not a number, is out of its range, or has its minimum above
its maximum, there is no formula, just a line saying why.

Each row of the function list says what the call takes and in what order, by
names that say what each place is for — "base, exponent", "z, low, high",
"before, after, n" — rather than by letters, which said nothing about which
place is which; the same names are what the line under the formula bar shows.
One convention runs through them: `z` is the value a function works on,
whatever is actually written there. The
list and those counts are both checked against the parser’s own table by a
test, so a function that gains or loses an argument cannot go on being
described with the one it used to have. An argument that may be left out is
shown in brackets with the value it takes when it is:
`z, [power=1], [angle_factor=1]`.

**Arguments are separated by a comma, and by nothing else.** A semicolon used
to serve as well: the parser turned it into a comma before reading anything, so
`LOGN(5;Z^2)+C` and `LOGN(5,Z^2)+C` were one formula, and the same went for the
two parts of a complex number. That is gone. A semicolon is now refused where it
stands — *Invalid operator: ;* — and the comma is the separator throughout, as
it is everywhere else in the syntax.

**Turning a point: `rotate(z, angle)`.** `z` turned clockwise about the origin
by `angle` radians, of which the real part is read: `z*e^(-i*angle)`. Clockwise
as the plane is drawn, whatever the view's own angle, which turns the finished
picture after it. A picture drawn from a point put through it turns clockwise
with it: `fbm(rotate(x,0.5),7)` is the motion of `fbm(x,7)` turned half a
radian clockwise about the origin, and
`ifiterl(rotate(z,0.5)^2+rotate(c,0.5), z^2+rotate(c,0.5))` is the Mandelbrot
set turned the same way. A whole number of quarter turns written with the
constants, `pi_2`, `pi` and `pi2`, is exact: a whole turn is no turn at all, to
the bit.

**The value of smallest or largest modulus: `argminm(z1, z2, ...)` and
`argmaxm(z1, z2, ...)`.** An argmin and an argmax by modulus: of `z1`, `z2`,
..., the one whose modulus is the smallest, or the largest, handed back whole,
real and imaginary parts as they are. `argminm(z, p, p2)` is whichever of the
three is nearest the origin. Of two with the same modulus, the one written
first; an empty place is passed over, and one value alone is `z1` itself. The
same means the same to within the last few bits, so `argminm(z^2, z_r90^2)` is
`z^2` everywhere.

**The smallest or largest real and imaginary parts: `argminx(z1, z2, ...)`,
`argmaxx(z1, z2, ...)`, `argminxa(z1, z2, ...)` and `argmaxxa(z1, z2, ...)`.**
The same over the real parts and the imaginary parts, each taken on its own, so
that the real part may come from one value and the imaginary part from another:
`argminx({1,2}, {-3,5}, {4,-6})` is `{-3,-6}`, and `argmaxx` of the same three
is `{4,5}`. `argminxa` and `argmaxxa` compare by absolute value and keep the
sign: `argminxa({1,2}, {-3,5}, {4,-6})` is `{1,2}`, the parts nearest to
nought. Of two parts alike, in all four, the one written first, `x` and `-x`
included, so `argminxa({1,2}, {-1,-1}, {2,1})` is `{1,-1}`. As with `argminm`,
absolute values a few bits apart count as the same.

### The palette probe

**View → Palette probe (click a point)** turns the pointer into a probe: click
anywhere on the fractal and the message line says **where in the palette that
point was drawn from**, as a number rather than as a colour —
*Palette place 12.375*, and nothing else.

The palette editor lays **31 colours** down, and the palette is built by walking
from each to the next **eight cells at a time**. So the number is the cell over
eight: `12.000` is exactly the editor's twelfth colour, `12.375` three eighths
of the way from the twelfth to the thirteenth. A cell is an eighth of a colour,
finer than anyone reads off the editor.

* With the **custom palette** in use the number is brought round to **`0` to
  `31`**, which is the editor's own numbering.
* With any other palette it is **left where it falls and runs far past 31** — a
  palette of 65534 cells reaches 8191. The number out of range is what says the
  palette is not the one the editor draws.
* A point that took the **inside colour** reads *Palette place none*: that
  colour is one flat tone no cell of the palette stands for.

What it is for is less "what colour is this" than **which part of the palette
the picture actually uses**, and the answer is often sobering. With the plain
`iter` colouring at 60 iterations the cells run 1 to 59 — `0.125` to `7.375` —
so the picture never touches the editor's colours 8 to 30 and editing them
changes nothing. A colouring that spreads, `iter + real` say, walks the whole
ring instead, several times over.

It reads the point rather than the screen, so it is exact: the same colour can
sit in two cells, and a truecolour picture blends two neighbouring cells
together, so no colour names a cell of its own.

**The bar.** Fractal → User formula opens a dialog about half as wide as a
1280×720 screen — some six hundred and fifty pixels, less on a smaller screen —
whose bar goes on to a new line when the formula does not fit on one. It goes on
**between names, never inside one**: a name or a number (`randsctile`, `z_p3`,
`0.6`) is kept whole, and a line may end anywhere else — after a bracket, a
comma, an operator. Qt's own word wrap was no use for this: it breaks where the
rules for prose allow, which in a formula is after a few commas and little
else, and then cuts a name wherever it has to. Only a name wider than the whole
bar is ever cut. The bar grows a line at a time with the formula, and once the
dialog would no longer fit a 720p screen it stops growing and scrolls instead.
It is still one formula on one line as far as anything else is concerned:
Return is OK rather than a new line, and a pasted formula has its line breaks
and tabs made spaces, which the parser reads as nothing.

**History...** under the bar opens the formulas used before — the ten most
recent, newest first, each once — which the old one-line bar kept in its
drop-down list. A formula too long for the window is listed as its start, three
dots and how long it is, `poly(z, {0.01097,0.00699}, {-0.05... (157 characters)`,
so that two that begin alike can still be told apart; the start ends between
names, like a line of the bar, and there is more of it the wider the window.
Double-click one, or pick it and press Use, and it goes into the bar whole. A
formula is added when the dialog is accepted with it, and only then: loading a
position that holds a user formula, replaying one, or rendering one with
`-render` runs the same `usrform` command but no longer pushes it into the
history, where each of those used to take the place of one you had typed.

**Up and Down** step through the same formulas without leaving the bar. Up,
from the first line of the bar, brings in the formula used before the one
shown; Down, from the last line, goes back towards the newest and then to what
the bar held before you began. The two small arrows beside the bar do the same,
each greyed when there is nothing further that way. A formula that is already
in the bar is passed over, and typing makes what you typed the place the steps
start from again.

The formula used last is shown faint in the bar: the whole of it while the bar
is empty, and the rest of it after what you have typed for as long as what you
type is how it begins. Tab puts it in the bar whole. Once what you type goes
another way the faint text goes too, and Tab moves on to the buttons as before.
The bar opens empty, with that formula faint in it, and OK on an empty bar uses
it; only the very first time, before any formula has been used, does it open
with the formula in use, `z^2+c`. Once a formula has been chosen with OK, it
opens with the formula in use written out in it, to be changed or kept, until
XaoS is closed.

**View → Status** shows the formula the same way: on one line if it fits the
window, on two if not — the second under the first, going on between names —
and when two do not hold it either, the second ends in three dots and its
length, `... (918 characters)`. The lines below it move down to make room, and
it is laid out again when the window changes width. It used to be a single line
that ran off the edge of the picture.

**Under the bar there is a line saying what the call you are in takes**, with
the argument you are writing in bold. Put the cursor inside `randsc(` and it
reads *randsc(**seed**, [size=1+i], [degradation=0.5+0.5i], [kaleidoscope=1],
[kaled_mirror=0], [skew=0])*; move past a comma and the bold moves with you. It needs
no more of the formula than an open bracket with a name in front of it, so it
is there while the formula is half written, which is when it is wanted. Put the
cursor outside every call and the line is empty.

Six of the shipped positions were written the old way and have been rewritten
with commas: `circle`, `heart`, `helloween`, `pentafrac`, `warriormask` and
`burnship`, all under **File → Load position → examples/Malczak**. **A position
of your own that has a semicolon in its formula will not load** until the
formula is written with commas — the message names the character, and the fix
is to open the formula and replace them.

**Leaving a place empty.** An argument shown in brackets may be left out in the
middle of a call as well as at the end, by writing nothing between the two
separators: `julian(z, ,3)` gives the first and the third and lets the function
say what the second is. Spaces make no difference — `f(z, ,5)` and `f(z,,5)`
are the same call — and an argument that is not in brackets must still be
written, so `poly( ,1,2)` and `sin(,)` are refused rather than guessed at.

What an empty place means is the function's own business. Most take the default
they declare; a coefficient of `poly` left empty is a term that is not there,
so `poly(z,1, ,1)` is `z^2 + 1`; and a branch of `ifiter` or `ifiterl` left
empty repeats the one before it, which is how a branch is given more than one
pass in the cycle. `ifiter(f(z), , ,g(z), , , , )` runs `f` for three passes
and `g` for five, and costs no more to evaluate than writing them out would:
where each choice leads is settled once, when the formula is parsed.

A user formula that has not been written yet says `z^2+c`. It used to say the
burning ship, which is a fractal of its own and a puzzle to meet as a starting
point.

**`ifiterf(rest, last)`** — evaluates `rest` on every pass but the final one
and `last` on that. The final pass is the last the iteration limit allows: a formula has
no way of knowing which pass will be the one that escapes, that depending on
the value it has not produced yet. Only the chosen one is evaluated.

**`ifiterr(before, after, n)`** — evaluates `before` while the pass number is
below `n` and `after` from `n` onwards. Only the chosen one is evaluated, as with the other
two, though the threshold had to be taught to the parser first: an argument
may now be marked as read by the selector rather than chosen by it, and is
then evaluated before the choice is made.

**The variables.** `z` is the running value; `c` is the point, which is the
pixel in mandelbrot mode and the constant in julia mode; `x` is the plain
coordinate, which is the pixel in either mode and does not change from pass to
pass; `n` is the iteration number. In the *User initialization* `z` is where `z`
would have started had there been no initialization, which is the same value
`x` is, so an initialization of `z` alone says exactly what saying nothing
says.

That last part is new, and so is being able to say it: `z` was registered on
neither of the two parsers the initialization is run through, and `x` on the
wrong one, so an initialization naming either was refused by the thread that
had to compute it -- while the dialog, whose parser has both, accepted it and
gave no sign that it was then thrown away. `n` was left holding whatever the
pixel before it had left behind, which is to say an initialization reading it
read the order the pixels happened to be computed in.

**`p1`, `p2` ... `p9999`** — the value `z` had on an earlier pass: `p1` on the
pass before this one, `p2` the one before that, `p9999` nine thousand nine
hundred and ninety-nine passes back. `p` is another name for `p1`. Before there
have been that many passes they stand at whatever the history starts from,
which *Fractal → Set p values on first iteration* decides: the point being
iterated when it is on, zero when it is off.

They used to stop at `p6` and were kept by shifting a six-place array along by
one every pass — a copy per place per pass, paid whether or not the formula
named any of them. That is why they stopped at six: at nine thousand it would
have been 320 KB of copying per pass, measured at twenty-four times the whole
cost of iterating `z^2+c`. The history is a ring now, written once per pass,
and only the places a formula actually names are read out of it, so `p9999`
costs what `p1` costs and a formula that names none costs nothing at all.
The reference window lists them among the variables.

**Suffixes on a variable.** `z`, `c`, `x`, `p` and `p1` to `p9999` take
suffixes that stand for the calls made on them most often:

| suffix | stands for |
| --- | --- |
| `_b` | `bship(…)` |
| `_bi` | `bshipi(…)` |
| `_br` | `bshipr(…)` |
| `_pM` | `parchment(…, M)` |
| `_paM` | `parchmenta(…, M)` |
| `_rNtD` | `rotate(…, N/D*pi)` |
| `_rN` | `rotate(…, N/180*pi)` |

They are read from left to right, each wrapping what the ones before it made:
`z_p3` is `parchment(z,3)`, `c_b_p2` is `parchment(bship(c),2)` and `p12_p2_p3`
is `parchment(parchment(p12,2),3)`. *M* is part of the name, so it is written
in figures — a whole number, one or more; `z_p0` is refused with a message that
says so. A turn, `_rNtD`, is *N*/*D* of half a turn clockwise, written in
figures the same way: `p4_r3t7` is `rotate(p4,3/7*pi)`; *D* is one or more,
while *N* may be 0, which is no turn at all. Without the `t`, *N* is in
degrees: `z_r45` is `rotate(z,45/180*pi)`. Not on `n`, which is a count and has
no second component for any of them to work on.

They are spelled out as the calls before the formula is read, so a suffixed
variable draws exactly what the calls written out draw and costs what they
cost; the formula is saved as it was written. Anything that is not one of the
seven is left alone and refused as the unknown name it is.

**Removed.** `powi`, `powdc` and `logcn` were second names for `pow` and
`logn`; `rad`, `deg` and `sign` were listed with no implementation behind them,
and a second `trunc` was shadowed by the working one. A formula using a removed
alias should use the name that remains — the function is identical.

**`erf(z)`** — the error function over the complex plane. Accurate to about
three ulp inside a bailout of two, where a fractal actually iterates.

**`poly(z, k1, k2, ..., km)`** — a polynomial in `z`:

    k1*z^(m-1) + k2*z^(m-2) + ... + k(m-1)*z + km

The first coefficient written multiplies the highest power and the last stands
alone, so the call reads in the order one says the polynomial. Worked out by
Horner's rule, which is m−1 multiplications rather than the m(m−1)/2 that
raising each power separately would take, and the more accurate of the two into
the bargain.

    poly(z,1,0,0)+c            the Mandelbrot, written out
    poly(z,1,0,0,{0.7,0.2})    z^3 + 0.7+0.2i

**`randsc(seed, size, degradation, kaleidoscope, kaled_mirror, skew, skew_mode, selfsim)`** — coherent
noise over the point, giving blobs rather than per-pixel snow. `size`
(default `1+i`) is the average width of a blob along the real axis and its
height along the imaginary one.
It is **gradient noise**, one octave of the motion the
[fbm modes](#fractional-brownian-motion) and `fbm()` sum. It was value noise,
and for the same reason as theirs it drew its lattice: the blobs went flat along
every line of it and came out squared off. The blobs are as wide as they were —
the lattice lies at three fifths of the size, and the field stops resembling
itself half as much at eleven sixteenths of the size, before and after — and
the values spread as they did, 0.2145 from the middle, the contrast curve of the
fbm taking gradient noise's narrower spread back onto value noise's. But every
value is a different one, and it costs 167 ns a call against 147. The five
mosaics are their lattice and are unchanged to the bit.
`degradation` (default `0.5+0.5i`, halving them each pass) shrinks them as
the iteration proceeds: the
size is multiplied by it at every pass, component by component, so `0.5+0.2i`
over `1+i` gives `1+i` on the first pass, then `0.5+0.2i`, then `0.25+0.04i`.
A zero in either component of either argument returns zero rather than dividing
by zero. Then come the two kaleidoscope arguments, `skew` (default `0`),
`skew_mode` and `selfsim`, each described below. Only the seed is required.

### The skew, and why these fields are hard to colour

The engine colours with the two components of the orbit: `real` and `zmag` read
one, `imag`, `angle` and `real / imag` the other. These fields hand back one
number for a whole cell, on the real axis, so every mode draws **one tone a
cell** — `zmag` and `iter + real` look like the value truncated, and the other
three have nothing at all to read. Measured over nine hundred pixels: 14 to 126
values for the first two, and exactly **one** for the rest.

Varying the value inside a cell cannot be done with one real number. The same
number decides whether the point leaves, so a value that moves across a cell
takes half the cell out and leaves the other half in, and the cell comes out
**cut in two by a straight line**. That was tried twice and cut the mosaics both
times.

`skew` does it with the second component instead, and it **turns** the value
rather than scaling it. How far it turns follows **how far out of the middle of
its cell** the point stands: with `out` running from nought in the middle to one
at the edge, the value is turned by twice the arc tangent of
`skew_re*out + skew_im`.

`out` is measured **in the cell's own geometry**, so what the colour draws
inside a cell is the shape the field is cut into, not a set of lines laid across
it — nought in the middle of a cell, one along the whole of its edge:

| field | what the colour draws inside a cell |
| --- | --- |
| `randsc` | its own blobs — the turn follows the level, so the contours are the field's |
| `randscq` | squares, about the middle of the square |
| `randsch` | hexagons, about the middle of the hexagon |
| `randsct` | triangles, about the middle of the triangle |
| `randscp` | its own polygon, shrunk in step by step — no two cells the same shape |

The **real part** of the skew is that gradient across a cell. The **imaginary
part** is a flat turn the whole cell shares: it shifts a cell's colour without
drawing anything inside it, so `0.4+0.2i` gives the shape's contours and a
per-cell shift together.

### What the skew draws: `skew_mode`

The seventh argument says **what varies inside the cell**. The numbers **add
together** rather than choosing one another out, so a call may ask for two of
them and get both.

| | |
| --- | --- |
| **1** (and `0`) | **the shape** — the cell's own outline, shrunk step by step. What a call that gives no `skew_mode` gets, and what is used when neither 1 nor 2 is named |
| **2** | **the rosette** — the angle round the middle of the cell, folded into as many turns as the kaleidoscope has wedges, so each cell carries the picture's own symmetry. Plain spokes when nothing is folded |
| **4** | **across the wedge** — a turn that follows where the point stands in its wedge of the kaleidoscope, the same in every wedge |
| **8** | **radial** — the modulus moves as well as the angle |

`3` is the shape and the rosette at once, which spirals. `11` is those two with
the modulus moving as well.

**`4` follows the kaleidoscope's own geometry.** It turns the value by
nothing on the edges of each wedge and by the whole of the turn the imaginary
part gives on its own — twice its arc tangent, 127 degrees for `2` — down the
line through its middle, and by the turn of the imaginary part times how far
across in between. Every wedge gets the same, so a kaleidoscope of six is still
a kaleidoscope of six, mirrors and all, and the turn is continuous across the
edges and the middles, which are where the fold mirrors. It does nothing when
nothing is folded, or when the imaginary part of the skew is nought. No
trigonometry, and it costs nothing at 64 bits of mantissa and a tenth of a call
at 113.

It was first **a different turn in each wedge** — the imaginary part times the
wedge's number plus one — meant to make the copies stop being identical. That
is the one thing a kaleidoscope's copies cannot be: a six-fold picture came out
as six unrelated slices with a straight cut at every join. The multiple also
ran up against half a turn, so four slices of six sat nearly on the real axis,
and there `real / imag` drew them as snow however `selfsim` averaged the noise.

What is left of that is a property of `real / imag`, which divides by the
imaginary part of *z*: wherever a turn carries it across nought the colouring
jumps from one end of the palette to the other, and the last scraps of the fine
passes decide the side pixel by pixel. A turn that sweeps across the wedge
crosses there for most settings. On a six-fold `randsct` coloured by
`real / imag`, with `selfsim` at one, an imaginary part of `0.25` left no grain
at all and `2` left bands of it beside the edges; a colouring that does not
divide by one component has none.

**`8` is the one that answers `zmag`.** A turn leaves the modulus where it is,
and `zmag` and the bailout read the modulus and nothing else — so no other mode
can reach them. The price is the one the skew was designed to avoid: the escape
moves with the modulus, so the figure is cut wherever the bailout falls inside a
cell. Pair it with a circular bailout and a colouring that reads the components
apart, or accept the cutting on purpose.

A skew of nought leaves every mode doing nothing, so `skew_mode` alone changes
no picture.

A straight ramp was written first — `skew_re*du + skew_im*dv` across the cell —
and it is what this replaces. It coloured, but it drew the same diagonal,
vertical or horizontal bands across every cell alike whatever the field was cut
into, and the bands ruined the picture.

At **`0`**, which is what a call that does not name it gets, the turn is
nothing, the imaginary part stays at nought, and every value is the number it
always was **to the bit** — the golden checksums from before the argument
existed pass unchanged, and a saved position renders identically. The `talc`
position, three noise calls and a `c` over 345600 values, comes out to the same
signature as the build before the argument.

**How much colour it gives.** The engine's index is
`(iter + quantity) * speed + shift`, so a spread of one in the quantity is one
band's worth at a speed of one. The spread of `imag` inside a cell:

| skew | 0.02 | 0.05 | 0.1 | 0.2 | 0.4 | 0.6 | 1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `randsc`, `randsct` | 0.08 | 0.21 | 0.43 | 0.83 | 1.5 | 1.9 | 2.1 |
| the three mosaics | 0.06 | 0.14 | 0.28 | 0.53 | 0.96 | 1.2 | 1.4 |

So **`0.3` to `0.6` is where a band appears at a speed of one**, which is the
thing these fields were missing. Counting distinct values would say `0.01` is
enough — nine hundred of them — but a thousand values inside a hundredth of a
band are all one colour.

**What it costs.** Scaling moved the modulus of the value, and a round bailout
looks at exactly that: a cell whose level sat near where the bailout falls came
out cut in two, and the mosaics lost their shapes. A turn leaves the modulus
where it is, so **under a circular bailout the skew is free at any strength** —
over 90000 pixels, at 0.05, 0.3 and 1, and over all five fields: not one pixel
leaves differently.

A bailout polygon is another matter, because it does not read the modulus but
the components, and a turn walks the value round a circle that can cross a side.
How far it can cross by is how far the shape's corners stand out past its sides,
and the numbers follow that — the fraction of the picture whose escape changes,
over the five fields:

| bailout shape | corners over apothem | skew 0.01 | skew 0.05 | skew 0.3 | skew 1 |
| --- | --- | --- | --- | --- | --- |
| circle | 1.00 | **0%** | **0%** | **0%** | **0%** |
| hexagon | 1.15 | **0%** | 0.0–0.8% | 0.7–2.2% | 0.4–2.4% |
| square | 1.41 | **0%** | 0.0–1.0% | 0.8–2.8% | 1.2–12.8% |
| triangle | 2.00 | 0.05–1.3% | 0.7–5.0% | 2.6–6.4% | 7.4–21.6% |

The **number** the bailout is set to moves it as well, and for the same reason:
what can change side is a value whose modulus falls between the polygon's
apothem and its corners, and where that ring sits among the cells is what the
number decides.

So the two wants pull against each other under a polygon, and there is no
arranging otherwise: the escape reads the two components of the value and so
does the colouring, so anything that gives the colour something to read is
something the escape can see. **Pair the skew with a circular bailout** and it
costs nothing at any strength. Under a polygon, either take the few per cent or
keep the skew at `0.05` and raise the colour speed instead.

What a turn cannot touch is **`zmag`**, which reads the modulus. Colour with
something that reads the two components apart: `iter + real`, `iter + imag`,
`angle`, `real / imag` outside, and `real` or `real / imag` in the incolouring.

Two things follow. The value is complex while the skew is not nought, so
`randsc(7,,,,,0.4)*z` turns `z` as well as scaling it. And the kaleidoscope
folds either way: measured over five fields, two, three, five and six wedges and
both mirrors, a turn of one wedge leaves every value where it was.

**`randscq(...)`** — the same field without the interpolation: a mosaic of flat
square cells instead of blobs. Same arguments, same meaning.

**`randscp(...)`** — the same field again with the curves taken out but not the
irregularity: one seed is scattered inside each cell and every position takes
the value of the nearest seed, which draws a Voronoi diagram — flat convex
polygons with straight edges, no two the same shape.

**`randsch(...)`** — the same again on hexagons: a honeycomb of flat cells. Of
the regular polygons that tile the plane this is the one without a grain —
every cell has the same six neighbours at the same six angles — so it reads as
a material rather than as a grid.

**`randsct(...)`** — equilateral triangles, alternating in orientation. A
triangular mosaic does have a grain, and that is what one asks for by choosing
it.

**`randsctile(tiling, seed, ...)`** — the same field over any of **forty-five
tilings**, which the first argument chooses; everything after it is what the
family takes, one place further along, so `selfsim` is the ninth. Every tiling
is scaled to a tile of unit area on average, so the first argument changes the
shape of the cells and not their scale. A number outside 1 to 45 draws nought.

| | |
| --- | --- |
| 1–3 | the regular tilings: squares, triangles, hexagons |
| 4–11 | the eight Archimedean ones, regular polygons with every corner alike: 4.8.8 (octagons and squares), 3.6.3.6, 3.4.6.4, 3.12.12, 4.6.12, 3.3.3.4.4, 3.3.4.3.4 (snub square), 3.3.3.3.6 (snub hexagonal) |
| 12–19 | their duals, which are not regular: tetrakis square, rhombille (the cubes), deltoidal trihexagonal (kites), triakis triangular, kisrhombille, and the prismatic, Cairo and floret pentagons |
| 20–32 | bricks, Flemish bond, herringbone, basketweave, Pythagorean (squares of two sizes), chevrons, squares and rhombi, houses (a pentagon, up and hanging by turns), rows of squares and triangles in two rhythms, hexagons among triangles, Greek crosses, T tetrominoes |
| 33–37 | Islamic stars: eight-pointed with crosses, six-pointed with hexagons, eight-pointed from 4.8.8, twelve-pointed from 3.12.12 and from 4.6.12 |
| 38 | Voronoi cells, irregular — `randscp`'s, with a value of its own |
| 39–43 | tilings that never repeat, from de Bruijn's multigrids: Penrose's rhombs, Penrose's kites and darts, Ammann–Beenker's squares and rhombi, and rhombi in twelve and in seven directions |
| 44–45 | by substitution: the pinwheel, whose triangles face every way there is, and the chair, Ls cut into Ls |

The **Tilings tab** of Help → User formula reference has a picture of each,
captioned as the Values tab lists it, and a double click on one copies the
start of its call — `randsctile(18, ` — to the clipboard, ready for the seed.
The pictures are drawn by `randsctile` itself, eight units square round the
origin, by `tools/randsctile-thumbnails.cpp`, and kept in the binary rather
than drawn each time the tab is opened. Kept pictures can go stale, so each is
stored with a fingerprint of what the function drew, and a test draws the same
points again and fails, saying which tiling, until
`cmake --build <build directory> --target randsctile-thumbnails` has drawn it
anew.

The periodic ones are **tables**, written by `tools/randsctile-tables.py`, which
builds each tiling from its geometry and checks it — twenty thousand points at
random, each of which must fall in exactly one tile — before writing it. The
Islamic stars are made from the Archimedean tilings: every polygon of eight
sides or more becomes a star with its points on the polygon's corners, and the
thin triangle between each notch of the star and the side goes to the tile
across that side, so two stars sharing a side make a rhombus between them and a
small polygon takes a notch on each side it shares with a star. Tiles may be
concave — stars, crosses, the T — so a point is placed in its tile by the
crossing number rather than side by side. The point is split into whole periods
in the working precision, as `randscq` splits it into cells, so a periodic
tiling is exact however far out.

The ones that never repeat have **no table** and are worked out afresh at every
point. Penrose's rhombs, Ammann–Beenker and the twelve- and sevenfold rhombi
come from **de Bruijn's multigrid**: families of parallel lines in a second
plane, a tile wherever two cross, named by the two lines — four whole numbers,
exact whoever asks. The point is placed by trying the crossings next to where
it lands in that plane, the families whose lines pass nearest first, which
finds it in four to eight tries on average. The kites and darts come from
Robinson's triangles cut level by level out of a wheel of ten round the origin,
the pinwheel from a right triangle cut into five, the chair from an L cut into
four; at each level a line or two decides which child the point is in.

**What it costs**, measured per call against `randscq`'s 220 ns on this
machine: the periodic tilings 255 to 380 ns, the ones that never repeat 410 to
680. They are worked in `double` in both builds, the place within a period
included — in long double the ones that never repeat took three times as
long — and at that the two builds drew all forty-five tilings alike to the
pixel, forty thousand points of each. Past 2³² cells from the origin, where
`double` would start to lose their tiles, the tilings that never repeat go flat
as the family does past its grid; the periodic ones hold out as far as the rest
of the family does.

The skew measures a tile as `randscp` measures its polygon, against the radius
of the largest circle the tile holds, so the contours are the tile shrunk,
concave ones included; the rosette turns about the tile's middle.

    z+randsctile(18,13,{0.3,0.3},{1,1})*0.25        Cairo pentagons
    z+randsctile(36,13,{0.3,0.3},{1,1})*0.25        twelve-pointed stars
    z+randsctile(39,13,{0.3,0.3},{1,1},5)*0.25      Penrose, folded five ways

**`fbm(value, seed, [intensity=4], [frequency=8], [octaves=4],
[roughness=0.5])`** — a fractional Brownian motion: gradient noise summed in
octaves, each at twice the frequency of the one before and keeping `roughness`
of its height — the same motion the colouring modes of that name draw, see
[Fractional Brownian Motion](#fractional-brownian-motion). What it draws is
**wear** rather than a pattern — stains and dents — because no octave is large
enough to see on its own and none is small enough to disappear.

Where `randsc` reads the position and can only read the position, **this reads
whatever you write in front of it**. That is the whole point of having it as a
function:

    fbm(z,7)          moves with the orbit
    fbm(x,7)          stands still on the plane
    fbm(z*3+c,7)      whatever that is
    z^2+c+fbm(z,7,0.1)*i    the set with a rough edge

The value and the seed are required; the rest have defaults. The motion runs
from **nought to `intensity` and never below**, so adding it to something cannot
pull that under nought. The seed is read the way `randsc` reads one, so the same
number means the same field in both. `octaves` is held between one and
twenty-four, and it is worth raising only when `roughness` is: at the plain half
the eighth octave carries a two hundred and fiftieth of the whole.

**It has no kaleidoscope of its own**, where the `randsc` family does, because
one is already there to compose with: `parchment(z, sectors)` folds the angle
of `z` into `|sectors|` sectors and `parchmenta` mirrors the alternate halves, so
`fbm(parchmenta(z,6),7)` says it, and says it where the reader of the formula
can see it.

The colouring modes under **Fractal → Outcoloring mode → Fractional Brownian
Motion...** apply the same motion to a colour. This one puts it where a
formula can use it.

| | |
| --- | --- |
| `randsc` | soft, curved |
| `randscq` | hard, regular, square |
| `randscp` | hard, irregular |
| `randsch` | hard, regular, hexagonal |
| `randsct` | hard, regular, triangular |
| `randsctile` | hard, any of forty-five tilings |

All six lay one cell over each unit square of the size in force, so `size`
means the same thing throughout: changing one letter changes the shape of the
cells and not the scale of the picture. A hexagon of circumradius one covers
2.6 unit squares and a triangle of side one covers 0.43, so those two grids are
scaled to match the rest rather than left as they come.

Each pass gets a field of its own. The iteration is hashed along with the
position, so a formula calling one of these once per iteration gets a new
value every time — including at a degradation of one, which leaves the size
alone. Degradation sets how big the blobs are on a given pass; it is not
what makes the pass different.

There is a floor under the size. A cell is found by dividing the position by
the size and the answer has to land in an integer, so the size cannot usefully
go below about the position over what an integer holds — a billionth of a
billionth of it. A degradation of a half reaches that in some sixty passes.
Past it there is no cell structure left to resolve and the field is one flat
value over the whole plane; it still changes on every pass and still differs
between the six functions, so a formula subtracting one from another does not
settle on zero and iterate to the limit for nothing. For a fade that stays a
picture the whole way, use a degradation near one.

All of them hash the position of the point and the iteration, never `z`, and
never any global state. So the same picture comes back on every redraw, at
any thread count, and in Mandelbrot or Julia mode alike. `randsc` is
continuous, so the two precisions agree to about 1e-19; the mosaics are step
functions and they can disagree on a hairline along the cell edges, which is
inherent in asking for hard edges.

A formula calling any of them turns boundary tracing off. That optimisation
fills a region it found one colour around without computing it — true of a
fractal, false of a noise field.

The old `rand` is unchanged and still depends on how many times it has been
called, so the same position does not redraw the same way. Prefer `randsc`.

### Kaleidoscopes

The two arguments after the degradation fold the plane before the field is
sampled from it. The first is how many wedges to fold it into, `1` — the
default — leaving it alone; the second, `kaled_mirror`, is which mirror does
the folding:

| kaled_mirror | |
| --- | --- |
| `0` (and anything else) | the far half of each wedge mirrors the near half, so every wedge is symmetric about its own bisector |
| `1` | the same the other way about, the near half mirroring the far one |

    randsc(13,{0.6,0.6},{1,1},6,0)     six wedges, each a mirror of itself
    randsc(13,{0.6,0.6},{1,1},3,1)     three wedges, folded the other way

Both folds are continuous where the wedges meet, so the noise stays
coherent and the two precisions go on agreeing; a fold that met itself unevenly
would show as a seam.

This is the only part of the family that costs trigonometry, and only a level
of two or more reaches it. A call that says nothing about it pays one
comparison.

### Getting a picture out of the noise

`randsc` returns a value in `[0, 1)`. Used alone the iteration never leaves a
bailout of 4, so nothing escapes and the image is flat. Multiply it, or let it
perturb an iteration that does escape:

    z+randsc(13,{0.35,0.35},{1,1})*0.25       blobs
    randsc(13,{0.15,0.15},{0.5,0.5})*2.5      brownian motion
    randscq(13,{0.15,0.15},{0.5,0.5})*2.5     scattered squares, shrinking
    z+randscp(13,{0.3,0.3},{1,1})*0.25        irregular polygons
    z+randsch(13,{0.3,0.3},{1,1})*0.25        a honeycomb
    z+randsct(13,{0.3,0.3},{1,1})*0.25        triangles
    z^2+c+randsc(13,{0.25,0.25},{1,1})*1.2    the set itself deformed

A degradation of 0.5 halves the blobs every pass, so after twenty iterations
they are a millionth of their size and below a pixel. For a slow fade over a
long run, use something near 1 — `0.97^60` is still 0.16.

An integer seed is exact in both builds; a fractional one is quantised to its
leading bits, which agree except for about one seed in fifty million.

### Every pass so far: `selfsim`

Each pass of these functions is a field of its own — the iteration goes into
the hash — with cells the degradation times those of the pass before. A formula
that calls one on every pass therefore reads a new and finer field each time,
and a colouring mode that reads the last pass reads the last field alone. At a
degradation of 0.75 the cells of a view five wide are below a pixel by the
sixteenth pass, and past that the inside is snow: a hundred passes of
`randsct(672,,{0.75,0.75},,,{2,2},6)+c` in julia mode put 70% of neighbouring
inside pixels a sixteenth of the palette or more apart.

The eighth argument hands back instead **the passes so far, averaged**, standing
to one another as the octaves of a fractional Brownian motion do: pass *n*
weighs d^(nH), where *d* is the degradation — the geometric mean of its two
components taken without their signs, so `0.75+0.75i` is 0.75 — and *H* is the
argument. The weights are divided by their total, so the answer stays among the
values averaged: in [0, 1] without a skew.

| selfsim | |
| --- | --- |
| left out | off — the one pass, to the bit. What a call that names nothing gets, and a place left empty |
| `0` | the plain average: every pass weighed alike, and what every *H* near nought gives — not off |
| `1` | the plain motion: each pass weighs *d* times the one before |
| `0.5` | rougher: the fine passes keep more of their weight, so more detail shows |
| larger | smoother: the first few passes take nearly all of it |
| negative | the fine passes outweigh the coarse ones, which is the snow back again |
| complex, `{1,2}` | the real part weighs as above, the imaginary part turns the passes — see below |

    randsct(672,,{0.75,0.75},,,{2,2},6,1)+c     the same, self-similar

On that formula the snow goes: neighbouring inside pixels come out 1.8 palette
cells apart on average rather than 35, and 0.6% of them more than sixteen apart
rather than 70%. What is left is the triangles at every scale at once, the large
ones carrying the small.

* **`selfsim` may be complex.** Then d^(nH) is complex too: d^(n·Hr) in size
  and a turn of n·Hi·ln d, so every pass is turned that much further than the
  one before and then averaged as a real *H* averages it — a spiral of
  octaves. At 0.75 an imaginary part of one is some sixteen degrees a pass.
  The weights are divided by **the sum of their sizes**, not by their complex
  sum: that keeps the answer within the largest of the values averaged. The
  complex sum would come near nought at some pass and blow every value up at
  that pass for every pixel at once, the weights having nothing to do with the
  pixel. The turns give the value an imaginary part even without a skew, so
  `imag` and `angle` have something to read. A degradation of one has a
  logarithm of nought and turns nothing; `{1,0}` is `1` to the bit; and
  `{0,2}` is every pass weighed alike, and turned.
* **Nought is not off.** d^(n·0) is one for every pass, so `0` is the plain
  average, and so is every *H* near it — from either side, and complex too.
  Nought was the switch at first, which made it the one value the curve does
  not pass through: `0.000001` was the plain average and `0` the last pass
  alone, a quarter of the range apart. The last pass alone is the far end of
  the curve, *H* running to minus infinity. To have no average, leave the
  argument out, or its place empty.
* **It is the skewed value that is averaged**, so the skew and every bit of
  `skew_mode` go on doing what they did, and the answer is complex when the
  skew makes it so.
* **An average draws the values together.** At 0.75 and *H* of one the spread
  is about two fifths of what one pass has, so raise the colour speed to get the
  contrast back.
* **A degradation of one** weighs every pass alike and gives their plain
  average, which settles toward a flat middle as the passes add up. That is
  what the definition says, and it is done as said.
* **Passes a call did not see are worked out when it is asked.** A call on a
  branch the formula takes only from the seventh pass still gets the first
  seven, and the answer at a pass is the same whichever route reached it. A new
  pixel is told by its position as well as by its pass: the pass alone, which is
  what `trap` goes by, would let such a call carry on the average the pixel
  before it left.
* **Nothing overflows.** The average is kept as one, each pass taking a share
  of it that follows from the share of the pass before, rather than as a sum and
  a total — so a negative *H*, or a degradation above one, whose weights would
  run past what the type holds, has nowhere to do it.
* **It costs** about a tenth more per call at 64 bits of mantissa and a seventh
  at 113. Off, nothing that can be measured.

### Figures instead of noise

`sierpinskyt`, `sierpinskyc` and `snowflake` stand where the noise stands, and
nothing about them is random: the figure is where it looks like it is, and
mandelbrot mode and julia mode draw the same picture, a shape in the plane being
in the same place either way.

**They are fractals of their own, not fields to multiply into one.** Written
alone — `sierpinskyt()` and nothing else — each draws its figure, the way
Fractal → More Formulae draws its **Sierpinski**, **Sierpinski Carpet** and
**Koch Snowflake**.

All three do it by **carrying the point to its parent**. Every part of one of
these figures has one: a hole in a gasket sits inside a bigger hole one level up,
a hole in a carpet inside the cell that was cut the same way, a triangle of a
snowflake on a side of the hexagon at its middle or on the free edge of another
triangle. The step onto the parent is a motion of the plane — doubling away from
the nearest corner for the gasket, blowing a cell up by the number of cells for
the carpet. The topmost part has no parent inside the figure, so its step carries
it out of the bailout, and a part *n* levels down takes *n* steps to get there:
**the pass a point leaves on is the level it stands at**, and the iteration count
is the picture.

What comes back on the pass a point leaves on matters as much as the pass
itself: **every outside colouring mode but the iteration count reads it**. So the
topmost part of each figure is thrown out rather than simply declared gone — the
gasket doubles its middle hole away from a corner and it lands outside the
triangle, the carpet scales its middle cell about the cell beside it, the
snowflake throws its middle hexagon out the way that sector faces. Each carries
where it came from with it, so `real`, `imag`, `angle`, smooth colouring and the
rest all have something to work on. Only a point that was never in the figure is
handed a number standing in for "gone".

A snowflake is read **from a hexagon out**, which is the thing to know about it.
It comes apart exactly into a regular hexagon at the middle, six triangles of
that hexagon's own side standing on its six sides, twelve of a third that on
their free edges, forty-eight of a ninth on theirs, and so on for ever. Three of
the six are the corners of the triangle the figure grew from and three are the
first bumps put on its edges, and **nothing tells them apart**: from the hexagon
out a snowflake has six-fold symmetry.

Read from the first triangle instead, five eighths of the figure is level one —
one flat triangle filling the picture, with the snowflake only in the fringe
around it, and nothing for the outside colour to say. Read from the hexagon, the
first two levels are five twelfths each and the rest come down evenly. A
triangle standing on the hexagon steps onto the largest triangle the hexagon
holds — corner on corner, three times the area — so it is blown up by the square
root of three and turned a twelfth of a turn; one standing on the free edge of
another triangle is blown up by three and turned to face the way that edge
faces.

**Every step expands**, and that is a rule rather than an accident. The gasket
doubles, the carpet blows a cell up by the number of cells, the snowflake by
three or by the root of three. A triangle standing on the hexagon could instead
be folded flat across the side it stands on, which lands it on one of the six the
hexagon is made of and is tidier; but a fold is an isometry, and an isometry has
no sensitivity to where the point started. Written inside a larger formula the
figure would then hand that formula a rigid picture of itself over five twelfths
of its area, and the formula would draw a flat region there. A test asserts the
three expansions.

The point really travels, and that is what makes these usable rather than merely
correct: `z` along the way is a point of the plane like any other, so the
colouring modes that read it, smooth colouring, and writing a figure inside a
larger formula all mean something.

A gasket and a carpet fill their shape, so every point in one has a level and
leaves on it. A snowflake does not fill its hexagon: it leaves six corners of
**ground**, and that ground is no part of the figure and has no level. It is
**turned half about**, which lands ground on ground, so it never leaves and comes
out in the **inside colour** — the empty space stays empty instead of taking a
band of the outside colour off the figure.

Turned, and not handed back where it stood, because **a fixed point is a stopped
orbit and not a bounded one**. Standing still, the loop ran every pass to the
limit with nothing changing; the incolouring modes that compare a pass with the
one before had nothing to compare; and `snowflake()` written inside a larger
formula handed that formula back the point it was already holding, where
`sierpinskyt()` and `sierpinskyc()` move every point they are given. Half about
is the choice over a sixth of a turn, which the figure's symmetry would also
allow: both land ground on ground, but half about keeps the point inside a square
and a circle as well as inside the hexagon. It leaves the distance from the
centre alone, so the incolouring modes that read that are untouched, and the
picture `snowflake()` draws is unchanged to the pixel.

That is the one place these figures cost something. A ground pixel is asked the
membership question once a pass for as long as it is looked at, where the other
two figures and the body of the snowflake leave on the pass their level names.
Drawn straight through the iteration loop, a whole snowflake costs about 2.4
times what it cost when the ground was given a band of its own. Boundary tracing
is left on for these formulas — their bands really are solid, which is the
condition for it — and the ground is one solid region, so what reaches the
screen is less than that number suggests.

Written inside a larger formula — `snowflake()^-2+snowflake()` and the like — the
three do **not** behave alike, and the reason is worth stating plainly because no
amount of work on the figure will change it.

A gasket is a **dust**: it has no area, its points never leave, and every one of
them is doubled every pass. A formula built on it has something chaotic under it
everywhere, at every depth. A snowflake is **solid**: ten twelfths of it is the
hexagon and the six triangles, which leave on the first and second pass, so a
formula built on it runs out of figure almost at once and draws whatever it draws
on its own. The detail is along the Koch boundary, where the levels run deep, and
the flat regions are the interiors, where they do not.

**What a pass knows is what that pass paid for.** The snowflake decides whether a
point is ground by walking down the Koch curve, and that walk is allowed **one
level per pass**. It used to run all twenty-four of its levels in a single
evaluation, so a formula written around the figure was handed the whole boundary
on its first pass and drew it in full however few passes it was given — at
`Iterations: 2` you still got every bump of the Koch curve, which no other
formula in XaoS does and which is not what an iteration count is for. Running out
of levels is not the same as being outside: a point out of the frame or above the
hull is ground and known to be ground now, while an undecided one is carried on
as part of the figure and asked again next pass with a level more to spend. The
picture `snowflake()` itself draws is unchanged — a point in the figure never
needed the deep walk, only the assurance that it was not ground.

What is left is the honest difference between the two figures, and no work on
either will close it. A gasket is a **dust**: no area, its points never leave,
every one of them doubled every pass, so a formula built on it has something
chaotic under it at every depth. A snowflake is **solid**, and ten twelfths of it
is the hexagon and the six triangles, which leave on the first and second pass.
Measured at one zoom — the fraction of pixels standing on a band edge —
`sierpinskyt()^-2+sierpinskyt()` reaches 17 per cent by twelve passes and
`snowflake()^-2+snowflake()` 2.5; both grow with the pass count, which is the
point, and where they stop is what the figures are.

`radius` means what `bailout` means and is read the same way: **as the square of
the distance**. What it draws is the shape a bailout of that number draws,
**inscribed in it exactly** — set the bailout to the matching shape and the same
number and the figure and the bailout lie over one another:

| | |
| --- | --- |
| `sierpinskyt` | the triangle of bailout **triangle −90°**, corner for corner |
| `sierpinskyc` | the square of bailout **square**, side for side |
| `snowflake` | the hexagon of bailout **hexagon 0°**, its six points on the hexagon's six corners |

The thing to know is that a bailout polygon stands its **sides** the square root
of the bailout from the centre — that is its apothem, not its circumradius — so
its corners are further out than the number says: twice as far for a triangle,
and by a seventh for a hexagon. `sierpinskyt(4)` therefore reaches 4 to its
corners while `sierpinskyc(4)` reaches 2 to its sides, and both are right.

Set the bailout larger than the radius and the figure no longer fills the shape:
there is a **margin** between the two, and set it smaller and the figure is cut
off. Both are what was asked for and neither is corrected. But the margin is no
part of the figure and has no level, so it is not given one: it is **turned by
the figure's own symmetry** — a third of a turn for a gasket, a quarter for a
carpet, half about for a snowflake — which keeps it outside the figure and inside
the bailout, so it never leaves and is drawn in the **inside colour** with the
incolouring modes working on it. It used to leave on the first pass and take the
lowest band of the outside colour, which drew the whole margin in one flat tone
and took a band off the figure.

A turn and not a mirror, though a mirror would serve as well for keeping it
where it is: what a figure hands back has to turn with the point, so that turning
the picture turns what is drawn on it, and a mirror turns it the other way. For
the same reason the middle of a carpet — the block of cells the border ring
encloses, which has no parent and so has to be thrown out — is thrown the way its
own **quarter** of the square faces, the quarters cut by the diagonals. Thrown
always the same way, as it was, it drew that middle as a ramp from one side to
the other with nothing across it; the square has four-fold symmetry and so should
what is drawn on it. A test asserts that each figure answers a turn of its own
order with the same turn.

**`sierpinskyt([radius=4], [kaleidoscope=1], [kaled_mirror=0])`** — the Sierpinski
gasket, in that triangle.

**`sierpinskyc([radius=4], [squares=3], [kaleidoscope=1], [kaled_mirror=0])`** — the
Sierpinski carpet, in that square. The square is cut into `squares` by
`squares`, the ring of cells along the border is kept, everything that ring
encloses is thrown away, and the same is done to each cell that was kept. So
the picture is **one square in the middle and 4×`squares`−4 around it**: eight
at three, which is the carpet as it is usually drawn, twelve at four, sixteen
at five. Two is the one number with no ring to speak of, and there the far
corner goes instead, which is a gasket again — a square cut in four with one
corner taken away is what a gasket is.

**`snowflake([radius=4], [kaleidoscope=1], [kaled_mirror=0])`** — the Koch snowflake,
its points on that hexagon's corners, banded by generation from its middle
out: the hexagon on the first
pass, the six triangles on its sides on the second, the twelve on their free
edges on the third, the forty-eight on the fourth. The six corners of ground the
figure does not cover are not banded at all — they never leave, and are drawn in
the inside colour.

Every argument has a default, so `snowflake()` is a call, and so is
`sierpinskyc( ,5)` — a lacier carpet at the default size.

**The kaleidoscope is the noise family's**, written last on each of the three
and meaning the same: how many wedges the plane is cut into, and which mirror
folds them. `1` — what a call that says nothing gets — folds nothing and leaves
the figure the number it always was, to the bit.

What it folds is different, though, and has to be. The noise folds the
**position**, which stands still for the whole orbit; a figure has no use for
the position and reads **z**, the point it is carrying down towards the part it
stands in, so z is what is folded. The picture comes out the same way — the
figure drawn in one wedge and repeated round the origin — and it holds all the
way down, every step being taken on the folded point and folded again on the
pass after. Inside the half wedge the fold leaves alone, the figure is the
figure.

    sierpinskyt(4,6,0)      the gasket six times round the origin
    sierpinskyc(4,3,5,1)    the carpet in five wedges, the near mirror
    snowflake(4,5)          five wedges of snowflake

A snowflake already has the six-fold symmetry with the mirror down each
bisector, so folding one into six wedges that way is the identity on the
picture: `snowflake(4,6,0)` comes out **pixel for pixel** the same as
`snowflake(4)` over 90000 pixels. Ask for five wedges, or four, to see it fold.

One thing to know about the carpet: what it cuts away it throws one of four
ways, the quarters cut by the diagonals of the square, and on a diagonal itself
the choice is a tie. A fold can land a whole ray of the plane on that diagonal,
and there the two sides of the tie are thrown opposite ways — a hairline along
the diagonal, which is the step the carpet has always had rather than anything
the fold does. Measured over ten thousand points at six wedges: every
disagreement sat on a diagonal, and the folded points themselves agreed to a
part in 10^16.

    sierpinskyt()        with Fractal -> Bailout shape -> triangle -90
    sierpinskyc()        with bailout shape square
    sierpinskyc( ,5)     a lacier carpet
    snowflake()          with bailout shape hexagon 0

None of them costs more than the noise beside them, pass for pass: measured
against `randsc`, the gasket 0.44, the carpet 0.54 and the snowflake 0.50 of it
at 64 bits of mantissa, and 0.50, 0.87 and 0.65 at 113. Reading a snowflake from
its middle made it cheaper as well as better to look at: six sevenths of the
figure is the hexagon or a triangle standing on it, and those are answered by
four multiplications and a comparison without walking the curve at all. What a snowflake costs
over a whole picture is the paragraph above, and is about how many passes the
ground takes rather than about what a pass costs. That was not free, and at 113 bits it
was very nearly lost — a square root and a division are both software there, and
either costs about what a whole figure costs. So the reciprocal of the square
root of the radius is kept on the call site rather than taken again every pass,
and the root itself comes back by multiplying the radius into that reciprocal
rather than by dividing; the gasket compares its three barycentric weights
scaled by a positive number, which changes neither which is largest nor which is
negative; the carpet counts in cells rather than in the plane, where the
multiplication by `squares` and the division by it cancel; and the snowflake
takes the child to walk onto from the edge whose bump it was found under, which
it had to find anyway. It walks the Koch curve in `double` besides, since the
figure stands at a fixed size and 52 bits of a fraction of one edge is more than
the 24 levels it draws can use. A test asserts the ratios, so a rewrite that
loses them says so.

## Palettes

Fractal → Palette asks for an algorithm number, and says what each one is
called after the number. 1 to 3 are XaoS's own; 4 to 7 were rebuilt after
measuring what the first three are made of, and 8 after measuring paintings.

| | |
| --- | --- |
| 1 | **dark and colour** — a near-black with a tint of its own and a colour, by turns |
| 2 | **black, colour, white** |
| 3 | **warm over dark green** — bright violets, reds and oranges over dark greens and teals, black or white every third |
| 4 | **smog** — dark and melancholy: greys, ochre, slate and dusty violet, with oxblood and scarlet among them |
| 5 | **warm over night** — rose, red, burgundy, brown, orange, ochre and yellow over teal, petrol, blue and indigo, in 3's skeleton |
| 6 | **favoured pairs** — the pairs of colours the first three put side by side most, set down whole between black and white |
| 7 | **random colours** — every stop a colour truly at random, and nothing else |
| 8 | **Kandinsky** — the gradients of his paintings, from mat to vivid and now and then to all but grey |

### What the first three are made of

Twenty thousand palettes of each, made as the program makes them, every colour
named by the nearest of three dozen reference colours in CIELAB, the colours
and the pairs of colours counted:

* **Anchors.** Black and white are a third to a half of every stop, and the
  colours sit between them with a period of two or three stops, so the pattern
  shows in the first few bands — which, in a palette some three thousand stops
  long, are all most pictures ever use.
* **1 and 2 hold 256 colours and no more.** They take the bottom byte of the
  generator, and the bottom byte of that generator is a generator of period 256
  on its own: red decides green and blue, and every colour is always followed by
  the same one. Out of twenty thousand palettes of 2, no colour was once
  followed by a different one. That is where their recurring pairs come from —
  pink beside yellow twenty-four times as often as chance, burgundy beside olive
  six, red beside petrol eight.
* **3 draws from two windows**: bright colours from violet round through red to
  orange, and dark ones from green round to teal. Its commonest pairs are a
  bright warm colour on a dark green.

### The four after them

Each was measured against the first three before it stayed: the Jensen-Shannon
divergence between the colours two algorithms show, by name, and between the
pairs of neighbours they show, over five thousand palettes — 0 for the same
palette, 1 for nothing in common. 1 and 2 stand 0.11 apart by that measure, 1
and 3 0.16.

* **4, smog**, is dark and spent where 1 is vivid on black. Deep stops are a
  colour barely above black, light ones an overcast grey with a tint and never
  white, and every fourth stop a plain grey. Its hues are walked from a ring of
  256 as 1 and 2 walk theirs, so neighbours recur as theirs do, but only over
  the hues of smog — ochre and olive, and steel, slate and a dusty violet — and,
  for a quarter of the ring, crimson to scarlet: oxblood when deep and a dimmed
  scarlet when light, kept saturated, since a dark red that is not reads as
  brown. One stop in five reads as red, against one in thirty in 1. It stands
  0.43 to 0.56 from the first three. It was first 1's mechanism on another ring
  of 256 colours, chosen as far from the classic ring as a ring can be, and
  measured 0.05 from 1 — nearer than 2 is: the likeness was the mechanism,
  black half the time and a colour from anywhere the other half, not the colours.
* **5, warm over night**, is 3's skeleton with the temperature turned round:
  warm colours of every brightness, from rose through red, burgundy, brown and
  orange to ochre and yellow, over night colours kept dark, from teal through
  petrol and blue to indigo. Both windows are 125 degrees wide, near 3's 135;
  they were a third of that at first and read as two colours. Navy is its
  commonest colour, and navy with olive, burgundy or brown its commonest pairs.
* **6, favoured pairs**, takes every pair of colours one of the first three puts
  one after the other at least three times as often as chance — sixty-six of
  them, with the two colours as they actually came out — and sets each pair down
  whole, the two colours touching, between a black stop and a white one.
* **7, random colours**, is every stop a colour drawn at random from the top of
  the generator, where 1 and 2 draw from the bottom: seventy-nine thousand
  different colours in twenty thousand palettes where 2 has 256, and no pair of
  them more than a fifth more common than chance. It had black and white every
  third stop at first, and measured 0.00 from 2: the rhythm of very dark and
  very light was all anyone could see. Without it, it has less range from dark
  to light than the anchored ones, which is what random means.

The four they replace were a spectrum, a duotone, a triad and a complementary
pair, reasoned out from the colour circle, and on the screen each was one
colour. They spread their hues along the whole palette, and the palette is some
three thousand stops long in the program — four to nine in the test that was
meant to catch it, which is why it did not — so a picture saw the first hue
alone. And they kept every stop a colour, deep or pale, with no black and no
white, so nothing in them had an edge. The test now makes its palettes as the
program does, and asks of all seven that the part a picture sees go from dark
to light and hold more than one colour; 8, which came after, is asked a little
less, and why is below.

A position saved with 4 to 7 before this change comes back in different
colours: the number and the seed are all a position records of its palette, and
what the number means has changed. One saved with 1 to 3 is unaffected, to the
bit, and one saved with 4 to 7 names an algorithm the original XaoS does not
have and will refuse.

### 8, Kandinsky

Made from two sets of pictures in his manner: four vivid vignettes — black,
vermilion, yellow, cerulean, violet and pink on cream paper — and one mat
picture, burnt orange, ochre, brown, sage and petrol on the same paper. The
vignettes give eighteen colours, by k-means in CIELAB, and each has a **mat
form**: the colour of the mat picture nearest it in lightness and hue, chroma
left out, since chroma is what the two differ in. Vermilion becomes burnt
orange, yellow ochre, burgundy brown, black a dark brown, cerulean sage, blue
petrol. The mat picture has no grey, so the grey stays grey. The aqua it seems
to have is a sage, 128,146,121: it reads as aqua only beside the orange.

Every palette draws a **mood**. Four in five fall evenly between the mat forms
and the vivid ones; the fifth go past the mat forms towards grey, down to
fifteen hundredths of their chroma, and one palette in twenty or so is all but
grey.

**Anchors come by accident.** One palette in ten may turn a stop here and there
to plain black or plain white: each stop after the first on its own throw, at a
rate the palette draws between one stop in twenty and one in ten, black or
white as the throw falls — no rhythm and no taking turns, unlike the anchors of
1 to 3. The other nine palettes in ten are exactly what they were before the
anchors came in: the throw was already made for every stop, and left unused.

What follows a colour is where **his gradients** take it. Wherever the paint
of the vignettes changes softly — over eight pixels, with no step larger than a
third of the change — the colours at the two ends were counted, and every stop
draws the next from those counts: paper goes on into a wash of yellow and then
yellow, black into vermilion (three times in ten) and vermilion into burgundy,
blue into mauve and mauve into pink, cerulean into grey aqua. The hard edges
were counted too and left out: most of them are paper beside paper of another
shade, and palettes made from them came out paper and grey. A palette starts on
the paper or on the black.

Over twenty thousand palettes, those of the top tenth of moods stand 0.06 from
the vignettes, by the same divergence as above, and those of the tenth above
nought 0.07 from the mat picture; from the other seven palettes they stand 0.39
to 0.67.

Because a gradient stays a while in one part of the colour circle, and 8 has no
black and white every few stops to fall back on, the tests ask less of it than
of the others. Where the palette is laid out long, forty entries a stop and
more, a picture sees ten stops or so, and one palette in a hundred is then a
single field — ochre with sage in it, petrol with vermilion — short of a third
of the way from black to white or of a second colour. And three stops, which is
what a short palette of 256 entries often is, are a single gradient.

## Watching the orbit

`trap` and `stripe` keep one number about a whole orbit rather than about the
point, which is the kind of quantity the engine's colouring modes cannot reach:
a calculation loop there is compiled to hand back a colour, and only the last
`z` and the one before it survive to be coloured by. Done in the formula it
costs the engine nothing.

Both hand back the value they were given until the last pass the iteration
limit allows, and what they gathered on that one. So a whole formula is

    trap(z^2+c, 3)

and nothing else: the fractal iterates as it would, and on the last pass the
value becomes the trap, which the inside colouring modes then draw. A point
that escapes never reaches that pass and keeps its ordinary outside colour, so
what these draw is the inside.

**`trap(orbit, shape, centre, size)`** — the nearest the orbit ever came to a
shape. `shape` defaults to 0, `centre` to the origin, `size` to 1.

| shape | |
| --- | --- |
| `0` | the centre itself, a point |
| `1` | a horizontal line through it |
| `2` | a vertical one |
| `3` | both, a cross |
| `4` | a ring of radius `size` |
| `5` | a square of half-side `size` |
| `6` | a diamond of half-diagonal `size` |

**`stripe(orbit, density)`** — the average of
`(sin(density * arg orbit) + 1) / 2` along the orbit. `density` defaults to 4 and is how many stripes go round a
turn; a whole number, or they do not meet where the turn closes. An average
over the orbit changes smoothly with the point even where the iteration count
jumps, which is what draws the fibres the method is known for.

    trap(z^2+c,0)                    how near the orbit passed the origin
    trap(z^2+c,3)                    a cross, which draws rays
    trap(z^2+c,4,{0,0},{0.5,0})      rings inside the cardioid
    stripe(z^2+c,6)                  six stripes to a turn

The running quantity lives on the call site, so two traps in one formula keep
their own and a thread cannot disturb another. Both turn boundary tracing off,
for the same reason the noise does: two neighbours that take the same number of
passes can still have seen quite different orbits, and a region filled without
being computed would be wrong.

These are not colouring modes, and cannot be: the modes live inside each
formula's compiled loop, which returns a colour directly, and there are
thirty-one of those with a positional symmetry table apiece. What is here works
for a user formula only.

## Bailout shape

Calculation → Bailout → Bailout mode. The iteration stops when `z` leaves a
region, which has always been a circle. The shape is visible in the bands
outside the set, so it is as much a drawing tool as a numerical one.

| shape | escapes when |
| --- | --- |
| Circle (classic) | \|re\|² + \|im\|² passes the bailout |
| Square | either component alone does |
| Diamond | \|re\| + \|im\| does |
| Real axis | the real component alone |
| Imaginary axis | the imaginary component alone |
| Both axes | both components at once |
| Triangle 0° / 90° / 180° / −90° | the point leaves a triangle of that orientation |
| Hexagon 0° / 90° | the point leaves a hexagon of that orientation |
| Octagon | the point leaves an octagon |

The polygons are measured by their **apothem** — the distance from the centre
to the middle of a side — so a polygon and the circle of the same bailout
touch along the sides rather than at the corners. Orientation is part of the
shape: a triangle turned by 120° is the same triangle, so 0°, 90°, 180° and
−90° are four different ones, while a hexagon repeats every 60° and so has two,
and an octagon every 45°, which leaves it nothing to choose. The triangle and
the hexagon therefore have a submenu of their own for the orientation. Their normals are worked out once per frame, so the inner loop costs
three to eight multiply-adds rather than a sine and a cosine per side.

Against the circle, the diamond changes about 39% of pixels and the real axis
44%. The silhouette of the set does not move — that is decided by what never
escapes — so look at the bands.

Written to a saved position only when it is not the circle, so a position that
does not ask for a shape stays loadable by any earlier version.

## Fractional Brownian Motion

One dialog on each side — **Fractal → Incoloring mode → Fractional Brownian
Motion...** and the same under Outcoloring mode — holding the three modes it
offers and the five numbers they are drawn from. It used to be a submenu, the
three modes as radio entries and the numbers behind a Settings dialog below
them; now it is a single dialog, ticked whenever one of the three modes is in
use, and OK sets the mode and the numbers together as one step of undo. A
position still saves the mode as `(incoloring N)` or `(outcoloring N)` and the
numbers apart, as `(infbmset ...)` or `(outfbmset ...)`, so a file from an
earlier version opens unchanged.

What it does is make a clean colouring look **used**: the bands keep their shape
and their order and stop being perfect, as though the thing had been left out in
the weather. It is not randomness pixel by pixel, which reads as grain and was
tried and thrown away; it is a noise field with a scale, so what it draws are
marks.

**Outside** the three modes are `fbm + smooth`, `fbm + iter` and `fbm` alone —
the smooth count worn, the banded count worn, and the noise on its own, which
draws clouds around the set with no count in them at all.

**Inside** they are `fbm`, `fbm + zmag` and `fbm + decomposition`. The first is
the interesting one: the inside is one flat tone by default, and this gives it a
surface.

### Gradient noise, and no grid

The motion is **gradient noise**: every corner of a lattice gets a direction,
and a point takes from each corner the slope that direction gives at its
distance. It used to be value noise — a number at each corner, blended by a
smoothstep — and that drew a grid. A smoothstep has no slope at either end, so
the field went flat along every line of the lattice, and since every octave's
lattice held the lines of the first, all of them went flat there together.
Across a line the slope was nought; the picture came out in squares, eight
pixels a side in `FBM_ERROR.xpf`, as though it had been worked out at a lower
resolution than it was shown at. Gradient noise is as steep on the lines as
between them — measured, 0.99 of it at the default settings and 1.08 at that
position's — and each octave's lattice is shifted against the one before, by
amounts no doubling ever makes whole, so no two share a line or a corner.
`fbm()` in formulas draws the same motion, and `randsc` is one octave of it.

What was kept: the value still runs from nought to the intensity and never
outside it; the **marks are the size they were**, the lattice running at three
fifths of the frequency so that gradient noise draws them as large as value
noise did (measured by how far the field moves before it resembles itself only
half as much: 0.56 of a cell at the default settings, before and after); the
**contrast**, which gradient noise alone has only seven tenths of — each octave
goes through a curve that takes its values onto the distribution value noise
had, monotone so that it moves no outline, and measured over the motion at the
default settings it swings 0.133 from its middle against 0.132 before; and the
cost, near enough — the modes a little faster than before, `fbm()` about an
eighth slower. What was not: a position saved with an fbm mode keeps its
numbers, its scale and its strength and **draws different marks**.

### The five numbers

The same dialog as the mode, below it. They are saved with the position.

| | |
| --- | --- |
| **intensity** | how many bands of colour the noise moves the value by. `4` is the default; below one it is a whisper, above ten the bands stop being bands |
| **frequency** | the size of the marks, as large as a lattice of that many cells to a unit of the plane would draw them. **This is the one to raise as you zoom in**: at the first view `8` reads well, at a span of `0.02` it takes about `200` |
| **octaves** | how many are summed, each at twice the frequency of the one before |
| **roughness** | what each octave keeps of the height of the one before it. `0.5` is the plain motion; higher is grittier |
| **seed** | the same picture every time. Change it for a different one of the same character |

**Octaves and roughness hold each other up.** At a roughness of `0.5` the eighth
octave carries a two hundred and fiftieth of the whole, so octaves past four or
five change nothing you can see — measured, four and eighteen came out the same
picture. Raise the roughness and the fine octaves have something to spend, and
then the count starts to matter.

### Sizing the marks by the count

Outside, two more fields at the foot of the dialog. **Noise scaling** says what
sizes the marks: `fixed`, where it starts, by the frequency alone, as above;
`iteration`, by the frequency raised with the escape count; `smooth`, by the
frequency raised with the smooth count. **Scaling factor** says by how much:
the frequency doubles that many times every ten iterations, so at `1` the marks
are half the size where the orbit took ten more iterations to leave, and a
quarter where it took twenty. At `0` the count changes nothing. Where the count
climbs, towards the edge of the set, the marks grow finer and follow the
detail.

A frequency that changes from one pixel to the next cannot simply be laid over
the plane: the field would stretch, the more the further from the origin. So
the motion is read at the two powers of two either side of where the count
stands, each a field of its own at a fixed frequency, and the two are blended,
as a texture is between its mipmaps, the blend taken back to the contrast of
one field. With `smooth` the marks change size without a seam; with
`iteration` they change at the edges of the bands, every band with a grain of
its own. Inside the count is the same everywhere, so the inside has neither
field.

Between two doublings two fields are read, and the colouring costs about twice
what it does fixed: 248 ns a pixel against 127, at four octaves. Where the
count falls exactly on a doubling, as every whole count does at a factor of
`10`, one field is read and the cost is that of `fixed`. With `smooth`, `fbm +
iter` and `fbm` are drawn by the smooth loop, which runs a few iterations past
the bailout to work the smooth count out. A factor too high takes the marks
below a pixel, where they turn to grain.

`fixed` draws as before, to the bit. A position saves the two as
`(outfbmscale 'smooth 1.5)`, and only when they have moved, so a position that
leaves them alone still opens in earlier versions.

### What it costs, and the one thing it will not do

The noise is worked out **once a pixel**, in the colouring, not once an
iteration. Over a picture of 90000 points at a span of `0.02` and 400
iterations, `fbm + smooth` took a fifth longer than plain `smooth` at four
octaves and a quarter longer at eighteen; at 4000 iterations, where the orbit is
doing more of the work, the same four octaves cost a tenth.

The marks are anchored **to the plane**, not to the view: it is dirt on the
thing, not on the lens. So zooming in magnifies them, and if you go far enough
you end up inside one mark and the picture is clean again. Raising the frequency
is the answer, and it is why the frequency is a setting rather than a constant.
It cannot be tied to the zoom instead: the engine reuses pixels computed at the
previous scale, and a colouring that moved with the view would leave them
carrying the wrong marks.

The modes are numbered **after** true colour, so every mode number a saved
position already holds still means what it meant.

## Tessellation

**Fractal → Incoloring mode → Tessellation...** colours the inside by the tiles
of one of the forty-five tilings of `randsctile`, laid over the final `z` forty
to a unit as the squares of `squares` are. Its dialog has four fields.

| field | |
| --- | --- |
| **Tiling** | which tiling, by the number `randsctile` knows it by and its name — `3: hexagons`, where it starts. The Tilings tab of Help → User formula reference has a picture of each, and the dialog's **Formula reference...** button opens it there |
| **Coloring** | what the colour comes from, all over: `angle`, the angle of `z`, where it starts; `tile-angle`, the angle about the middle of the tile the point is in, which makes each tile a small wheel of colour; `zmag`, the value of the mode of that name; `none`, nothing but the tiles |
| **Tiles** | how each tile stands apart from its neighbours: `turned`, moved along the palette by an amount of its own, where it starts; `shaded`, the same, and moved by an eighth of a turn's colours more from its middle to its edge, a bevel; `edged`, the same, and the outer part of the tile moved by half a turn's colours more; `flat`, one colour of its own, whatever the colour comes from |
| **Intensity** | how far apart along the palette the tiles are set: it multiplies every amount a tile has of its own, its turn, the bevel of `shaded` and the edge of `edged`. At `1`, where it starts, the tiles are as described here; at `0` only what the colour comes from is left, so `angle` is a plain decomposition and `zmag` plain `zmag`; in between the tiles show faintly, and above `1` more strongly. Measured with **View → Palette probe (click a point)**, at `1` a tile is moved by up to about ten places, in every style and on any palette, so that `0.1` moves it by up to one place and `0.01` by up to a tenth |

The mode stands between the modes that repeat and the decompositions, and the
settings of both reach it. **Frequency (periodic modes)** and **Function
(periodic modes)** reach the tiles as they reach every periodic argument of the
inside: at frequency 2 the tiles are half the size. The [decomposition
settings](#decomposition-settings) of the inside reach the two angles, which
are cut and walked as the decompositions' are. **Sectors**, **Rotation**,
**Repetitions**, **Direction** and **Speed** reach both; **Angle of** reaches
the angle of `z` alone, the one about the tile's middle having no use for it;
**Rings per unit** makes rings of the modulus for the angle of `z`, through the
frequency and the function as for the decompositions, and for the angle about
the middle that many rings from the middle to the edge, which follow the tile's
shape. `zmag`, `none` and a flat tile read none of them.

A tile's own amount comes from the hash that names it. Whatever the colour
comes from, it spans as much of the palette as a turn of the angle does, about
ten places of the palette probe on any palette, so that a decomposition setting
moved leaves the tiles' colours where they were and the intensity moves every
style alike; `none` with `turned` is the same as `flat`. `tile-angle` puts a
whole turn of the colours into every tile, which at the size the tiles have is
a great many colours to a few pixels: a **Speed** below one, or a frequency
below one, makes the wheels readable.

With **Coloring** at `angle`, **Tiles** at `turned`, **Intensity** at `1` and
the decomposition settings where they start, the mode draws what it drew before
it had a choice, to the bit. At an intensity of `0` the tiles still show with
`tile-angle`, whose angle is measured from each tile's middle. The tilings that
never repeat go flat, with no amount of their own, past four thousand million
tiles from the origin.

The periodic tilings cost about what the other inside modes do, 120 to 210 ns a
pixel; the ones that never repeat, which are located afresh at every point, 250
to 490. `tile-angle`, `shaded` and `edged` measure where the point stands in
its tile, which costs up to two thirds more on the periodic tilings and little
more on the others. A position saves the mode as `(incoloring 30)`, the tiling
as `(intessellation 39)`, only when it is not hexagons, the colouring as
`(intessellstyle 'tile-angle 'edged)`, only when it has moved, and the
intensity as `(intessellintensity 0.5)`, only when it is not one.

### Outside

**Fractal → Outcoloring mode → Tessellation...** has three modes, as Fractional
Brownian Motion has: `tessellation + smooth`, the tiles worn by the smooth
count; `tessellation + iter`, by the whole count; and `tessellation`, the tiles
alone. The tiles are laid over the pixel's place in the plane, not over the
escape point, which jumps from one band to the next and would give only grain,
as it did when the motion was tried there.

| field | |
| --- | --- |
| **Mode** | one of the three |
| **Tiling**, **Coloring**, **Tiles**, **Intensity** | as inside, with settings of their own. `angle` is the angle of the escape point and `zmag` the log of its modulus, as `iter+log(mag)` adds it; except in `tessellation + iter` with `fixed` or `iteration` scaling, both are read a few iterations past the bailout, where the smooth count is worked out, and their place on the palette is moved towards the place of the same point one iteration on as far as the smooth count has gone towards the next iteration, so that they run on across the edges of the iterations instead of breaking there |
| **Frequency** | tiles to a unit of the plane, `8` where it starts: the size of the tiles, which has to be raised as you zoom in, as the motion's frequency does |
| **Tile scaling** and **Scaling factor** | what sizes the tiles, as [Sizing the marks by the count](#sizing-the-marks-by-the-count) sizes the motion's marks: `fixed` by the frequency alone; `iteration` or `smooth`, by the frequency doubled factor times every ten iterations of that count |

Between two doublings the tiles are read at both sizes and their two places on
the palette are blended, the short way round, so that every pixel is a colour
of the palette and the palette probe names it: where the tiles of the two sizes
lie far apart on the palette, the blend runs through the colours between them.
Between two doublings the tiling is read twice, which doubles its cost. A
factor of `1` doubles the frequency ten times every hundred iterations, which
takes the tiles below a pixel soon: a factor of a few tenths is a better start.
The outside's [decomposition settings](#decomposition-settings) reach the two
angles, **Iterations per band** making bands of the count for the angle of `z`
and rings from the middle to the edge for the angle about the middle.

With **Intensity** at `0` and **Coloring** at `none`, `tessellation + iter`
draws as `iter` and `tessellation` one colour. A position saves the mode as
`(outcoloring 21)` to `(outcoloring 23)`, and the settings in one command,
`(outtessellation 5 'tile-angle 'shaded 0.6 40 'smooth 0.4)`, only when one of
them has moved.

## More colouring modes

Calculation is not what decides the colour of a pixel: the colour comes from a
formula in the final `z`, the parameter `c` and the iteration count, and there
is one such formula per mode. Twenty-two more of them, in a submenu of their
own under Fractal → Incoloring mode and Fractal → Outcoloring mode, above the
true-colour submenus.

**Inside**, where the orbit never escaped and only the final `z` and `c` say
anything:

| mode | |
| --- | --- |
| `real/mag` | the cosine of the angle: shading that closes on itself where `atan2` has a seam |
| `max(\|real\|,\|imag\|)` | the square norm, so the bands are squares where `zmag`'s are circles |
| `\|real\|+\|imag\|` | the same bands turned by an eighth of a turn |
| `min(\|real\|,\|imag\|)` | near zero along either axis, so rays |
| `\|z-c\|` | how far the orbit settled from the parameter, which tells the bulbs apart |
| `\|z*c\|` | the two moduli against each other |
| `angle(z)-angle(c)` | the settled direction measured against the parameter |
| `real*imag` | a saddle, four lobes about the axes |
| `sin(real)*sin(imag)` | a grid laid over where the orbit settled |
| `sign(imag)` | two flat tones: a decomposition of the inside, as binary decomposition does to the outside |
| `frac(mag)` | contours at every eighth of the modulus |
| `log(mag)` | `zmag` with the contrast moved onto the small values, where an attracting orbit spends its time |
| `cos(\|z\|)` | rings about where the orbit settled, eight to a unit of the modulus |
| `hexagons` | three waves a third of a turn apart, which add up to a lattice of hexagons |
| `spiral` | five arms about where the orbit settled, wound once to every factor of e in the modulus |
| `cos(\|z-c\|)` | rings about the parameter, which tell the bulbs apart as `\|z-c\|` does |

Eleven of the inside modes repeat — `cos(mag)`, `mag*cos(real^2)`,
`sin(real^2-imag^2)`, `squares`, `sin(real)*sin(imag)`, `frac(mag)`, the four
at the foot of the table and `tessellation` — and **Frequency (periodic
modes)**, the first field of the inside Coloring speed dialog, says how often.
It multiplies the argument of what repeats, so at 2 the sines turn twice as
fast, `squares` draws squares half the size and `frac(mag)` sixteen contours to
a unit of the modulus where it drew eight. In `cos(mag)` it narrows as well the
bands that choose between the sine and the cosine. At one, where it starts,
they draw as they always did, to the bit, and the other modes never read it. A
position saves it as `(incolorfrequency 2)` only when it is not one, so a
position that leaves it alone still opens in earlier versions.

**Function (periodic modes)**, under it, bends the argument by one of the
[colouring speed functions](#colouring-speed-functions) before the frequency
multiplies it, so that the bands come round faster where the function climbs
steeply and slower where it flattens: `square` and `cube` crowd them towards
the edge and spread them out about nought, `log` and `atan` the other way, and
`sin`, `cos` and `triangle` fold the argument back on itself, so that the bands
turn and come back. It reaches every periodic function of the eleven, whose
argument `a` goes in as `k·f(a)`, `k` being the frequency: the sines and
cosines, the modulus of `frac(mag)`, the real and imaginary parts whose stripes
make the squares of `squares` and the tiles of `tessellation`, and in
`cos(mag)` the bands that choose between the sine and the cosine as well. In
`spiral` the five arms stay five, since a number of turns that is not whole
would leave a seam where the angle wraps: the frequency and the function act on
the winding. A periodic function inside the argument of another would have its
own argument bent too. At `ident`, where it starts, nothing changes. A position
saves it as `(incolorperiodicfun 6)`, by the function's place in the list
counting from nought, only when it is not ident.

**Outside**, where the count and the escape point are what there is:

| mode | |
| --- | --- |
| `iter+angle` | the direction it left by, blended into the count: the bands acquire a twist |
| `iter+log(mag)` | how far past the bailout it went, a cheaper smoothing than the log of a log |
| `iter+real*imag` | biomorphs made continuous rather than thresholded |
| `max(\|real\|,\|imag\|)` | which side it left by, with no count at all |
| `iter banded` | the count folded into eight bands, showing the shape of the level sets rather than their number |
| `\|real\|-\|imag\|` | how lopsided the escape point is |

The numbers the older modes have do not move, so a saved position goes on
loading as it did.

Colouring speed and colouring shift now reach smooth and smooth log, which
they never did: those two returned a pixel of their own rather than going
through the step the other modes end with, so both controls did nothing at all
while either was chosen. At the settings they come with — speed one, shift
nothing — the step is the identity, so no picture that was saved before moves.

Smooth and smooth log follow the bailout shape. They interpolate between one
pass and the next by asking where the orbit crossed the bailout, and they used
to ask it of the modulus whatever shape had been chosen — so escaping on a
square and interpolating on a circle put better than a fifth of the escaping
points, and half of them with a diamond, outside the band they belong to. Each
shape now hands over the quantity it actually tests and the threshold it tests
it against. For the circle the two are the same thing, so nothing that was
drawn before moves.

They also work in Newton mode, where an orbit converges rather than escapes: the
quantity is then how far the last step moved and the threshold the convergence
limit, and the interpolation is the same question asked of a number going down
instead of up. The two Newton fractals, which had no smooth variant at all, have
one.

**Newton convergence**, in the Calculation menu, is read at last. The limit was
written into the iteration as a millionth, so the setting was offered, saved and
reloaded while nothing ever consulted it.

**Smooth and smooth log** have moved into that submenu on the outside menu.
They interpolate between one iteration and the next using how far past the
bailout the orbit went, which needs a formula that escapes on the bailout —
twenty of the thirty-one do, and the other eleven either converge (the Newtons)
or stop on a test of their own (the Sierpinskis, Koch, the Clock). For those
the mode does nothing at all, which is not something the first list should
offer. The user formula, which could always have had it and did not, has it
now.

What these modes cannot do is anything that needs the orbit rather than its
end: an orbit trap, a stripe average, a Lyapunov exponent, distance
estimation. Those need a value carried from one iteration to the next, which
in this engine means a second compiled copy of every calculation loop. `trap`
and `stripe` in a user formula do it instead.

### Decomposition settings

**Fractal → Incoloring mode → Decomposition**, and the same under Outcoloring
mode, sets how the decompositions cut the turn: binary decomposition and color
decomposition outside, `sign(imag)`, `Decomposition-like` and
`fbm + decomposition` inside, and the angles of the tessellations, inside and
out. With every field where it starts — nought, and one, right and one for the
last three — they draw as they always did, to the bit.

| field | |
| --- | --- |
| **Sectors** | how many each repetition of the turn is cut into. Nought is the mode's own: the two half-planes of the binary ones, the unbroken turn of the others. The binary ones colour alternate sectors, so an odd number is taken up to the even one above it — two sectors of a colour would meet. The colour ones become that many flat steps |
| **Rotation** | the degrees the sectors are turned by, anticlockwise |
| **Angle of** | inside only: the angle of `z`, of `z-c` or of `z*c`. `z-c` centres the sectors on the parameter, and `z*c` turns them by the parameter's angle |
| **Rings per unit** (inside) | rings of the modulus of what the angle is of, alternate ones told apart: the binary ones become a polar chequerboard. They go through `k·f(a)` as every periodic argument of the inside does, so the frequency and the function of the periodic modes reach them |
| **Iterations per band** (outside) | bands of that many iterations across the sectors: with binary decomposition, the grid of external rays and equipotentials |
| **Repetitions** | how many times the turn repeats: its sectors, and for the colour ones the palette, start again in each. Any number, though a part of one leaves a seam where the angle wraps |
| **Direction** | right, the way they always went; left, the other way round; both, forwards and back again in each repetition — a mirror, with no seam when the repetitions are whole |
| **Speed** | for the colour ones, how much of the palette a repetition spans: above one, more colours in each, not more repetitions. For the binary ones, how far apart the colours of alternate sectors are: at one as they always were, at nought one colour, at two twice as far — binary decomposition moves the odd sectors from the count towards the count backwards, `sign(imag)` its second tone from the first |

A position saves them as `(indecomposition 8 22.5 'z-c 6 2.5 'both 1.5)` and
`(outdecomposition 6 30 2 3 'left 2)` only when they have moved, so a position
that leaves them alone still opens in 2.5. Moved, a decomposition is no longer
symmetric about the real axis, and XaoS stops drawing one half as the mirror of
the other.

### Edges

**Fractal → Incoloring mode → Edges**, and the same under Outcoloring mode,
draws of that side only the lines where its colours change, and nothing between
them. The dialog asks how thick they are, in pixels, parts of a pixel too; at
`0`, where it starts, the side is coloured whole. The two sides are apart:
edges outside round a set coloured inside, the other way round, or edges on
both.

Which lines there are is up to the colours and to nothing else: they are told
by how far along the palette the colour is, after the coloring speed and the
function, whatever the mode works it out from. `iter` gives the edges of the
iterations because its colours change there, `binary decomposition` the
external rays with them, a tessellation its tiles; where the colour goes on by
degrees, as in `smooth` or `zmag`, there is a line at every so much of the way,
as a map has its contours. The line round the set is always there. Where the
colour changes at once a line has that of the brighter of its two sides; where
only one side has edges, the line round the set is drawn on that side alone,
and is half as thick.

**Insensitivity to palette change** is how far the colour goes along the
palette from one line to the next. `1`, where it starts, is what an iteration
of `iter` is at a coloring speed of one; more leaves out the smaller changes,
less brings them out, and at `0` any change at all is an edge and the picture
is whole. It goes by the palette, so a slower one has fewer lines: at a
coloring speed of `0.5`, `iter` keeps every other iteration, as it does at `2`.
Where the colour runs through so much in less than a line is wide the lines
close up and the picture is filled, with the colours it has without edges: some
modes go by hundreds of colours, and ask for a greater number. What is measured
is how far along, not the colour itself, so a line goes on where the colours
either side of it happen to be the same. True colour and the picture of an
orbit trap are not read from the palette and are told by their colours, where
they change at once, whatever it is set to.

The thickness is in pixels of a finished picture 1920 pixels long on its longer
side, Full HD, the same at every zoom and with any antialiasing or none: the
antialiasing only smooths the lines. At any other resolution the lines are
thicker or thinner in proportion, so that the picture looks the same: a
thickness of `4` is eight pixels at 3840 by 2160, and two in a 960 by 540
window. They do not get thinner than a pixel for that, so one of `1` is still a
pixel in a small picture. While a zoom runs the lines grow and shrink with the
picture, are drawn anew when they are twice as thick or two thirds, and once
more when the view rests.

Between the lines there is nothing: the layers under show through, or the
background, or, with **View → Layers → Transparent**, the chequerboard, and the
saved image is transparent there. The edges belong to the colouring, so each
layer has its own. Each point is compared with those around it, so a picture
with edges takes several times as long.

A position saves them as `(outedge 2.5)` and `(inedge 1)`, only when they are
not nought, and the insensitivity as `(outedgeleast 4)` and
`(inedgeleast 0.25)`, only when it is not one. They take the place of the two
edge filters, which worked on the finished picture; the other filters of that
kind, 3D, starfield, stereogram, interlacing, motion blur and emboss, are gone
too. A file that uses one of those still opens and is drawn without it, and one
that uses an edge filter is drawn with edges of one pixel on both sides.

## Orbit traps

**Fractal → Incoloring mode → Orbit trap** and **Outcoloring mode → Orbit
trap** set a shape in the plane and colour a point by what its orbit does
there. The trap looks at every pass, not at where the orbit ended, so it works
on both sides and one trap serves both. The colouring speed, the frequency and
the rest of a side's settings apply to it as to any other mode.

| field | |
| --- | --- |
| **Mode** | `orbit trap` colours through the palette; `image orbit trap` brings a picture's own colours |
| **Image** | in place of the shape, with `image orbit trap`: the **...** button chooses the picture |
| **Trap shape** | point, horizontal line, vertical line, cross, ring, square or diamond. A picture is a rectangle and does not use it |
| **Center**, **Size**, **Rotation** | where the middle is, the radius of a ring (half the side of a square, half the diagonal of a diamond, the width of a picture), and the degrees it is turned by, anticlockwise |
| **Pass that counts** | the closest one, or the first or the last that falls in the trap. With a picture that has holes, the first lays the later passes under it and the last lays them over |
| **Trap width** | how near counts as in the trap. At nought, any distance does for the closest; for the first and the last give it a width |
| **Points of the orbit to skip** | the first point is the pixel itself, where the formula starts there: at nought the shape is seen where it lies and then wherever the orbits carry it, at one only where they do |
| **Color from** | the distance, the iteration, the direction from the middle or the distance from it (the modulus) |

Where the trap caught nothing, the lowest layer has the flat colour inside and
the iteration count outside; a layer above others leaves them to be seen. To
have nothing there instead, the holes of a picture included, tick **View →
Layers → Transparent**: one layer is enough.

The picture is a PNG, JPEG, WebP, BMP, GIF or SVG, transparency included. The
field shows the name of the one in use: leave it to keep that one, empty it to
have none. A side longer than 4096 pixels is reduced.

An SVG is a drawing, and has no pixels until it is drawn: **SVG only, pixels of
the longest side** says how many, from 16 to 16384, and starts at 2048. The
more there are the closer the trap can be looked at before it blurs, and the
more memory it takes, four bytes a pixel. How large it lies on the plane does
not change with that. For a render from the command line, `-svgscale 4` draws
each four times as large, and takes any number above nought, up to 1024, within
the same limits. A position saves the size as `(trapresolution 4096)`, only
when it is not 2048.

Of an SVG only what is in the file is drawn: a picture it links to, on disk or
on the network, is left out, so embed it in the SVG first. A compressed one,
`.svgz`, is not read.

A position keeps the picture in one of two ways. By default it is a copy in a
folder `xaos-images` beside the position, which names it by a relative path:
move the two together. With **File → Embed trap images in positions** ticked it
is written in the file itself, in base64, and nothing else is needed; the
position grows by a third more than the picture. Images saved with their
position in them always embed it. A path that leaves the position's own folder
is refused, since a position may come from anyone.

## Layers

**View → Layers** opens a panel that floats over the picture, and closes it. It
lists the layers, the highest first, up to sixteen. The one selected is the one
every menu works on: its colouring, its palette, its trap. The tick shows and
hides a layer, a double click renames it, and each change is a step of the undo
history.

The keys of the program work in the panel too, on the layer selected: `P` for
another palette, `+` and `-` to shift it by one, and the rest that the menus
show. Only what the part one is on has a use for stays with it: digits, `+` and
`-` in a number, the up and down arrows in a list, a name while it is being
typed.

**Add** makes a layer that shares the calculation: another colouring of the
same orbits, which are worked out once whatever the number of such layers.
Changing the formula, the iterations or the bailout changes all of them. **Add
independent** makes one with a calculation of its own — its formula,
iterations, bailout, plane and seed — which takes the time of another picture;
its name is in italics. The tick **Calculation of its own** turns one into the
other. All the layers look at the same place, so while any of them is
independent choosing a formula keeps the view instead of going to that
formula's own.

Each layer has an opacity and a blending: normal, multiply, screened, overlay,
add, difference, lighten, darken, subtract, hard light, soft light, pin light,
color dodge, color burn, exclusion, hue, saturation, color and luminosity. They
blend in the colour values as they are, the way image editors do; subtract is
centred on grey, so that two equal colours give a middle grey and not black.
Under the lowest is the background colour, or nothing with **Transparent**: the
screen shows a chequerboard there, and PNG and WebP images keep the
transparency.

The four from hue on take the colours apart: each has what it is named after
from the layer, and the rest from what is under it. So **color** gives the
picture below the hue and the saturation of the layer and leaves its lights and
darks as they are, and **luminosity** does the opposite; a grey has no hue to
give, and leaves grey what it is laid over. The two that shift the palette,
last in the list, are told below.

### Shifting the palette of a layer

With the blending **shift-palette-up** or **shift-palette-down** a layer is not
drawn. It moves the palette of another one instead: at each point the brighter
it is, the further along that palette the other is read, on with the first and
back with the second. **Layer to shift** chooses which, the one below unless
told, above or below it as well. **Multiplier** is how far: with the 1 it
starts at white moves it by 64 entries, which are eight colours of the palette
the program opens with, with 2 by twice that, and black never moves it. The
opacity counts too, half of it moving half as far.

Several layers can move the same one, and their shifts add up; one can move
another of these further down before it does its part. What has no place on the
palette stays where it is: a flat inside, true colour, the picture of a trap.

### Colours as light

Blended as they are, colours stop at black and at white: two bright layers
added are white, two dark ones multiplied are black, and which colours they
were is lost. The tick **Colors as light** of the panel keeps them, from the
palette to the screen, and only at the end are they turned into what the screen
shows. Left at its starting values the picture is the same to one or two steps
of 256, too little to be seen, but for what is added: that no longer stops at
white but nears it, keeping its tint.

- **Exposure** brings back what is too dark or too bright. It counts doublings:
  1 is twice the light, -1 half of it.
- **Contrast**, below 100, draws the dark and the bright together, so that both
  can be seen at once; above, it parts them. The tint stays.
- **Saturation** is 1 for the colours as they are and 0 for greys; above 1 it
  goes as far as the screen can show and no further.
- **Black, white and gray remember the tint** gives those of the palette, too
  faint to be seen, the tint of the colours beside them. The exposure brings it
  back from black and from white, the saturation from grey. A palette without
  colours has none to give.

The exposure is that of the whole picture, not of a layer.

### The transparency palette

**Fractal → Palette → Transparency palette**, and the button of the panel, give
the layer a second palette, of opacities. It is a list of numbers from 0 to
100, `100 0 60` for instance, spread evenly over **Length** palette entries,
joined by straight lines and repeated; **Shift** moves it along. A palette of
the editor is 248 entries long, so at that length the opacities keep in step
with its colours, and at any other they drift across them. The flat inside has
no place on the palette and has an opacity of its own. An empty list is no
transparency.

### What it costs

With one layer, no trap, no transparency and the colours not kept as light
nothing has changed: the old loops draw, to the bit. Otherwise every point is
worked out by a loop that keeps the orbit, without boundary tracing or the
symmetry of the formula. The first of those has a grid of its own, half a pixel
away, so adding a layer to a picture with a flat inside moves it by that much,
as choosing an inside colouring always has.

A position saves these only when they are used, so one that leaves them alone
still opens in 2.17:

```
(orbittrap 'ring 0.125 -0.25 0.75 30 'first 0.2 1 'direction)
(trapimage "xaos-images/76084d6d869afc66-face.png")
(alphapalette "100 0 60" 60 3.5 30)
(layershift 2 1 1.5)
(layerlight #t -1.5 60 2 #t)
```

## Colouring speed functions

**Fractal → Incoloring mode → Coloring speed**, and the same under Outcoloring
mode, is one dialog for all that takes the value a colouring mode hands over to
a place in the palette. The **function**, chosen from a list, bends the value
before the **colouring speed** and **shift** are applied: the palette is read at
`f(v) × speed + shift`. In a column of its own beside them is the
[speed change after ITER](#speed-change-after-iter), which acts on the value
before the function has it. The inside's opens with the frequency and the
function of the modes that repeat, which act on the mode itself; see
[More colouring modes](#more-colouring-modes). OK sets the lot as one step of
the undo history.
For the modes that count — iter, smooth and the rest — `v` is the iteration
count itself, so a function can be thought of in iterations. Every one is odd,
`f(−v) = −f(v)`, so a quantity that changes sign keeps it.

These were four entries of the menu: the speed, the shift, a submenu of the
functions and the speed change's own dialog. A position is written and read
exactly as it was, and the commands those entries ran are still there for a
script.

`sin`, `cos` and `triangle` go round: the colouring speed, applied after them,
says how many palette entries one turn spans, and leaves how often it comes
round as it was. That is the **initial speed** of the speed change, applied
before them: with both groups off and the initial exponent at one the function
is handed `s0·v`, so 2 brings the turns twice as close together and 0.5 sets
them twice as far apart.

| | |
| --- | --- |
| `ident`, `log`, `atan`, `sin`, `cos`, `square`, `cube`, `square root`, `cube root` | what there always was, unchanged to the bit |
| `log log` | `log(1 + log(1 + v))`, for the deep zooms where log alone still packs the bands too close: at a million iterations log gives 13.8 bands and this 2.7 |
| `exp` | `e^v − 1`, the other way from log: it opens the small values out. For the quantities that stay small — the components true colour and the decompositions read; at a count of ninety it is already past 10³⁸ |
| `triangle` | the sine with its curves straightened: the same period and height, the palette walked forwards and back at a steady pace instead of lingering at the turns |

The new ones come after the old, so every number a saved position holds still
names what it named.

### Speed change after ITER

The lower part of the same dialog is not a function but a change to whichever
function is chosen: up to an iteration you name, the function goes on exactly as
it was; past it, the count it is handed runs faster or slower, so the colours
speed up or slow down from there and not before. With `square root` chosen and
ITER at 40, the colours are the square root's up to 40 iterations and the square
root of a count that is gathering pace after that. It holds an initial exponent
and speed and then two groups, each set apart by a rule:

| | |
| --- | --- |
| **Initial exponent** | the exponent from the start to the first ITER of a group that is on: the count becomes the plain power `v^p0`, the same whether the groups are on or off, and with both off it runs on for every count. At one, where it starts, the count is untouched up to the first ITER |
| **Initial speed** | what that stretch's pace is multiplied by: `s0·v^p0`. At one, where it starts, it changes nothing |
| **ITER** | where the group's stretch begins, in the units the function is handed. At nought or below it begins at the start — which makes `ident` a power with any exponent at all |
| **Exponent** | the stretch's exponent, from its ITER to the next one or on: how the stretch bends. It starts from the count the one before it came to, `f(ITER)`, and adds `s·ITER·((v/ITER)^p − 1)`, whose pace at ITER is `s·p`: above one the colours speed up from there, below one they slow down |
| **Speed** | what the stretch's pace is multiplied by — linear where the exponent is a power: at an exponent of one the stretch is the straight line `f(ITER) + s·(v − ITER)`. At one, where it starts, it changes nothing |
| **Mode** | **off**, **jump** or **smooth**: whether the group is used, and how its stretch is joined to the one before |
| **Radius** | in smooth alone, and shown only then: how many iterations the join takes on either side of ITER. Any number from nought, which is the jump |

With both groups on and the first ITER below the second, the count is `v^p0`
up to `i1`, goes on from there at the pace of `p1`, and from `i2` at the pace
of `p2` — **each stretch at its own exponent and speed**, never `p0·p1` or
`p0·p1·p2`. With `p0` = 2, `p1` = 1 at 50 and `p2` = 2 at 100, all jump and
every speed one, the count on `ident` is `v²` up to 50; `v + 2450` from 50 to
100, an exponent of one going on at a pace of one from the 2500 the square
came to; and from 100 `2550 + 100·((v/100)² − 1)`, squared again from a pace
of 2 there. A speed of 3 on the first group makes the middle stretch
`2500 + 3·(v − 50)`. The lower ITER goes first whichever group holds it, and
**at the same ITER the second group replaces the first**, radius, speed and
all; a group at an ITER of nought or below puts its own exponent and speed on
the first stretch.

**A group that is off is left out**, its ITER with it:

| first group | second group | the count runs at |
| --- | --- | --- |
| on | on | `p0` up to the lower ITER, then that group's exponent up to the other ITER, then the other's |
| off | on | `p0` up to the second's ITER, then `p2` |
| on | off | `p0` up to the first's ITER, then `p1` |
| off | off | `p0` for every count, the plain power `v^p0` |

Both start off, and the initial exponent and every speed at one, where nothing
at all is done to the value, so every function gives to the bit what it gave
before there was such a thing.

The two ways of joining, as they change the count handed to the function
(written for `ident`, where the count is what the palette sees, with `f(ITER)`
the count on coming to ITER — `ITER^p0` at the first — `p` the group's exponent,
`s` its speed and `r` its radius):

| mode | from ITER − r to ITER + r | past it |
| --- | --- | --- |
| **jump** | — | `f(ITER) + s·ITER·((v/ITER)^p − 1)`: the pace turns at ITER at once, which shows as a ring where the bands change pace |
| **smooth** | the pace goes in a straight line from the one the count has at `ITER − r` to the one it has at `ITER + r`, half way at ITER, with a parabola about ITER added that gives back what the line cut off the jump's corner | the jump's count, to the digit |

**Smooth** is symmetric about ITER and changes the colours inside the radius
and nowhere else: before `ITER − r` and past `ITER + r` the picture is the
jump's. Where both paces are steady the parabola is nothing and the corner is
cut as a parabola cuts it — with the count untouched up to an ITER of 50 and
an exponent of nought past it, a radius of 10 makes it 47.5 at ITER, a quarter
of the radius short, and 50 again from 60 on; from a pace of one to one of
three it is two at ITER. Where a pace bends the parabola gives back what the
bend adds: after `v²` up to 50 and an exponent of one, a radius of 20 takes the
pace from 60 at 30 to 1 at 70, 45.5 at ITER, and goes on from 70 as `v + 2450`,
as jump does.

It used to blend the two stretches' paces as each would have gone on: the
square's pace, still growing, kept growing well into the rounding, so it hardly
fell before ITER and was half way down only half a radius after it, and what it
gained moved every colour past the rounding on — by 133 bands at a radius of 20.

The parabola never takes the pace below the slower of the two ends. Where it
would — a slow pace turned very fast over a short radius, as a hundredth power
over ten iterations — it is held there, and the count past the rounding is
moved on by what that keeps back. A radius wider than the first ITER stops
short of nought, and two that would overlap are cut down alike so that each
stays between its neighbours — radii of 40 and 40 between ITERs 30 apart become
15 each.

An exponent of 100 is legal and useless past ITER: a few iterations on, the
bands are finer than the pixels and the colour is noise. With the second group
at ITER 50 and an exponent of 2 and the first at 100 and 1.5, both jump, and an
initial exponent of one, the count on `ident` is 30 at 30, `50·1.5²` = 112.5 at
75, and `200 + 100·(1.5^1.5 − 1)` = 284 at 150: the stretch from 100 starts
from the 200 the one before came to, at a pace of 1.5.

There used to be four modes, and positions saved before the radius name them —
1.8.0's `outcolorfunafter`, and `outcolorfunchange` with two groups and no
radius. They are read into the two there are, with every speed at one:

| saved as | read as |
| --- | --- |
| off, jump | the same |
| smooth, which rounded the corner in the logarithm of the count, a little on either side of ITER however far | smooth at a radius of three quarters of ITER: within four hundredths of ITER of what it drew up to an exponent of one and a half, a tenth up to two |
| continuous, which went on from ITER at the pace the count came with | smooth at three quarters of ITER, with the exponent `0.66 + p/4 + 0.09·p²` — one at one, where continuous changed nothing either — within twelve hundredths of ITER of it up to a half |

Found by setting the curves side by side over four ITERs: such a picture comes
out alike, not to the pixel. A position whose speed change is no more than one
group in jump, the initial exponent and every speed at one and the rest as it
starts, is saved as 1.8.0 saved it, `(outcolorfunafter 40 1.5 'jump)`, and
opens in 1.8.0 and draws there the same. Anything else is saved as 2.0 saved
it, in the order of the dialog without the speeds,
`(outcolorspeedchange 1 40 1.5 'smooth 10 50 2 'off 10)`; and the speeds, only
where one of them is not one, apart as `(outcolorspeedlinear 1 3 1)` — the
initial speed and the two groups' — so that a position that does not use them
still opens in 2.0. The speed change alone, as its own dialog had it, is the
command `outcolorspeedgroups`, with its twelve fields in their order.

### Past the end of an int

The palette is reached in 256ths of an entry through an int, and a value past
what an int holds — 8.4 million bands — was converted anyway, which is
undefined: every such pixel took one and the same entry. `cube` reaches it at
204 iterations, so a cube-coloured picture past that was a flat patch; `exp`
and a large speed change reach it at once. It now lands where its value says, wrapped
round the palette as any smaller value is; one too large for its 256ths to fit
a double lands on the first entry, as an infinity always did. Inside an int nothing
moves. Outside it, the one change to a picture saved before is in smooth
colouring of Magnet and Magnet2 far from the set, which was one flat colour and
now shows the bands the count describes there.

Two smaller repairs came with it. Choosing a speed function moved the tick in
the inside colouring menu rather than in its own. And **initstate**,
which every position begins with, did not put the fbm's five numbers back to
their defaults — a position saves them only where they differ from those, so one
loaded after another that had moved them drew with the other's; it now resets
them, and turns the speed change after ITER off with them.

### The count, whole

The value a colouring mode hands over lost digits on its way to the palette in
two places. Smooth colouring made its count an int of 256ths of an iteration
before the colouring speed, the function or the speed change had it; and what
the function gave back was a float, which past 65 536 entries keeps less than
a 256th of one and past sixteen million not even a whole one. Neither shows at
a speed of one, where a 256th of an iteration is a 256th of an entry. Both show
as soon as something runs the colours fast: with a speed change taking the
count from nought to ten thousand entries an iteration, a view at thirty
iterations, where the pace was 2500, came out in stripes of one colour eight
pixels wide, each a 256th of an iteration and ten entries from the next, where
the palette should have run through every entry between.

The count now goes on whole, and the function, the colouring speed and the
speed change are worked in the build's own type, as the formulas are — long
double in the ordinary build, `__float128` in quad — and give back what they
work out. The two builds colour as alike as they did: on the pictures tried
they differ where they always did, in a deep zoom whose orbits quad works out
further, and nowhere else.

Two things are kept as they were.

* **An infinity** — the middle of a potential gone to infinity, the ground
  round a formula that escapes at once — lands on the first entry, as a value
  that is no number does. Made 256ths in a float, every such value used to
  come out infinite and land there; what colour an infinity should take is
  anybody's guess, and this way it takes the one it always took. A finite
  value past what a float holds lands where it says.
* **A value on the edge of a 256th** stays on it: the value is rounded to a
  256th of a 256th before it is cut to a 256th, since the colouring tells
  nothing finer. The real part of a Newton orbit comes to rest on a root, at
  one or at minus a half, which puts `iter+real` exactly on such an edge, and
  the last digits of the convergence would put each pixel on one side or the
  other — a 256th of an entry, which nobody sees, until an edge filter draws
  every such pixel as an edge and the contours come out toothed like gears.
  The float used to round most of them away and left notches; now there are
  none.

Rendered against the build before at 640×480 — before the change in the next
section — of the 169 examples 83 drew to the pixel as they did and 71 more
differed by a single level in at most 113 pixels. Of the other fifteen, the true-colour and smooth-log ones — `perb4`,
`spiral4`, `truecol1`, `truecol3` — differ by up to five levels in up to a
seventh of the pixels, their components having come back as floats too;
`edge` has lost its notches; and the rest differ in a handful of pixels where
a value sat on the edge of an entry and a filter or a palette drawn without
blending shows the step. Magnet and Magnet2 in smooth colouring change the
most: far from the set their count is negative, which the int, read as
unsigned, took four thousand million 256ths on, and the float then drew in
steps of an entry or two — flat patches with hard edges where there is now the
gradient the count describes.

On a picture that comes out the same it costs two to five per cent in the
ordinary build, and seven to twenty in quad, where the logarithms of the count
and the functions are worked in software. Where the stripes become a gradient
the render takes longer as well: solid guessing fills a pixel only from
neighbours of one colour, and the picture written out is larger — the view at
thirty iterations, at 1200×1200, took 1.07 seconds where its stripes took 0.30.

### The smooth count's pace

Smooth colouring adds to the count of whole iterations how far into the last
one the point escaped. It worked that out where the bailout falls between the
quantity before the escaping pass and after it, linearly in its logarithm. The
count runs on unbroken from one iteration to the next that way, but its pace
does not: from one pass to the next the quantity is all but squared, so the
pace changes across every iteration and turns at once where the next begins.
In a view 2.6×10⁻⁷ across, where the count goes from 59.94 to 60.02, it turned
by 4.26 at the edge between the two. At a colouring speed of one that moves a
colour by a few hundredths of an entry; with a speed change running ten
thousand entries an iteration, it is the bands changing density at a stroke
along every edge of an iteration.

Now the orbit is carried on past the bailout until its squared modulus passes
a million — three or four passes more for a square — and the fraction is taken
in the logarithm of the logarithm, where a squaring is a step of one length:

    n + ln(ln T / ln s) / ln(ln m / ln s)

with `s` and `m` the squared modulus either side of a million, `T` the bailout
and `n` the passes made. The passes past the bailout take themselves back, and
the degree is the orbit's own, `ln m / ln s`, so a cube is counted as a cube.
The count stays within a tenth of an iteration of what it was, and its pace
runs on: the turn of 4.26 in that view comes out at 1.0000, and along a ray
from outside the set the turns of 1.3 to 1.8 at every edge at 1.0025.

| | the count |
| --- | --- |
| the Mandelbrots, Triceratops, Mandelbar, Lambda, Manowar, Spider, Phoenix and Octo, on the circle | carried past the bailout |
| a user formula escaping on the circle | carried past it while the orbit grows as a power of one and a half at least, and counted at the bailout where it does not |
| the three Barnsleys | at the bailout: they multiply the orbit by `c`, so that its logarithm grows by a step instead of doubling, and the count at the bailout is already the right one for them |
| Newton, Magnet, Catseye | at the bailout: they converge, or test their escape their own way |
| every bailout shape but the circle | at the bailout |

The shapes stay as they were because each measures the orbit by something that
turns with it, while every pass doubles its angle: carried on with its own
measure, the degree came out unsteady enough to make the turns worse — the
hexagon's from 1.28 to between 1.67 and 3.57 along that ray — and the square's
even turn back.

Of the 169 examples, the 154 that do not colour smoothly draw to the pixel as
they did before this. The fifteen that do change by up to thirteen levels in up
to nine tenths of the pixels — `eye` by up to 39, where its palette's
neighbouring entries lie far apart, and `spiral4`, whose smooth log on a
true-colour palette magnifies any change in the count, in the middle of one
small detail. Against 2.1, with the changes of the section before, 84 draw to
the pixel as they did and 59 more differ by three levels at most in at most 500
pixels.

It costs those passes and two logarithms more for every pixel that escapes: on
the smooth pictures tried, 11 to 28 per cent in the ordinary build and 18 to
20 in quad, where a logarithm in `__float128` takes 946 ns against 39 in long
double; a picture that does not colour smoothly is unchanged. Worked in double,
the four logarithms would have cost 8 to 19 per cent in the ordinary build and
saved 8 in quad — a double carries the fraction to sixteen digits, where a
speed of ten thousand needs nine — but the colouring is worked in the build's
own type throughout, as the formulas are.

## Fast Julia mode

**Fractal → Fast julia mode**, or the key `j`, opens a small window beside the
picture with the Julia set of the point under the pointer, drawn again as the
pointer moves. The mouse goes on working on the picture as ever: zooming, the
selection, the palette probe. The window can be moved, resized and closed, and
is where it was left the next time.

It shows the first layer alone, the lowest in the list, whichever is edited and
whatever is over it: its formula, a user formula with its `p1`, `p2` and the
others included, its iterations, its colouring and its palette. While the
pointer moves the picture in it is as coarse as it has to be to keep up; when
the pointer rests it is drawn at the full size. While the main picture is being
calculated the window waits.

Nothing of it is in the picture: not in the saved images, not in the renders,
not in the positions. Up to 2.17 it was drawn in a corner of the picture
itself. A file that has `(fastjulia #t)` still opens, and opens the window; an
animation rendered from one no longer has the Julia set in it.

## Zooming

**Selection zoom** (View → Zoom) replaces the continuous zoom with a rectangle:
drag with the left button and release to go there, as Ultra Fractal does. Zoom
in only. The rectangle is forced to the aspect ratio of the window by growing
its short side, never by cropping the long one, and it works correctly with the
fractal rotated.

**Fixed steps**, in the same submenu:

| | |
| --- | --- |
| Zoom in 2× | `Ctrl` `+` |
| Zoom out 2× | `Ctrl` `-` |
| Zoom in 10× | `Ctrl` `Alt` `+` |
| Zoom out 10× | `Ctrl` `Alt` `-` |

They scale about the centre of the view, so they undo one another exactly.

## Turning and centring the view

**Fractal → View** sets the centre, radius and angle by number. Under the
angle it has two tools for those same fields. They fill the fields in and do
nothing else: OK applies what they show as one step of undo, Cancel none of
it, and a saved position never hears of them.

**Slices** cuts a full turn into that many equal ones, and **−** and **+**
turn the angle back or on by one: 60 degrees for six, 360 for one. With none,
the two are disabled. The turns are counted from the angle they started from,
so six sixths are a whole turn to the last digit; typing an angle, or changing
the slices, starts the count again from there. The number of slices is kept
while XaoS runs, for the next time the dialog is opened.

**Center by axis** moves the centre straight across the picture (**R**) or
straight up it (**I**) until the origin is in the middle that way, at the
angle in the dialog. Unturned, that is the real or the imaginary part becoming
nought and the other kept. Turned, it is the same along the picture's own axes:
R at 90 degrees clears the imaginary part, and R and then I bring the origin to
the middle at any angle. A centre already there is left alone, and a part the
turning leaves as rounding is taken for nought, so the field says 0 and not
1e-17.

The turn itself is worked in the build's own type, pi and all. It was worked
from a double pi, which in the quad build also meant a double sine and cosine:
a pair that is a turn only to sixteen digits, so the centre of a turned view
was drawn 5e-17 of its distance from the origin away from where it was. Below
1e-16, where quad is for, a view turned by 30 degrees showed another place
altogether. A quarter turn is now exact. In the ordinary build a turned picture
is the same but for pixels at the edge of its precision: 52 of the 64 examples
with an angle are unchanged, the rest move scattered pixels where the detail
is finer than the arithmetic.

## The same picture with any number of threads

A picture used to come out a few pixels different, now and then, when it was
drawn with several threads: `examples/Hubicka/julia3.xpf` rendered with four
threads on a busy machine differed in 26 of 3000 renders, by up to 37 pixels
along its filaments, and never with one thread.

The pixels came from solid guessing. It fills a pixel from the rows and
columns already calculated round it when they agree, and in Mandelbrot mode
uses the same neighbours to decide whether a pixel is worth checking for
periodicity. The guessing runs in passes — every sixth row first, then the
rows between — and the passes ran in all the threads at once with nothing
between them: a thread went on to the next pass while the others were still at
the last, and a row was marked done before it was calculated. So whether a
neighbour counted as calculated depended on how far the other threads had got.

Each pass is now two phases, its rows and then its columns, and every thread
finishes one before any starts the next; what a phase calculates is not used as
a neighbour within it. The neighbours are then the same whatever the number of
threads, and the 3000 renders all come out alike. With one thread the order is
the one it always was.

**Antialiasing** was never the cause, though three examples drawn with it —
`circle`, `helloween` and `warriormask` — came out different from one render
to the next. What differed was the message with the formula's name: it went
after five seconds of the wall's clock, and a render slowed down by a busy
machine drew it in fewer frames, or in none. In a render a message now lasts
five seconds of the animation's own time, whatever the machine; in the window
nothing changes.

Of the 169 examples rendered with one thread, 167 draw to the pixel as 1.8.0
drew them: `galaxy` has its stars from the clock, and `heart` now keeps a
message that 1.8.0, timing it by the wall's clock, had taken away before the
picture was drawn. Rendered eight at a
time on four cores, once with one thread and three times with four, all of
them draw alike but `galaxy`.

## Aspect ratio

**View → Aspect ratio** resizes the window once, so that the image takes the
shape chosen: 1:1, 4:3, 3:2, 16:10, 16:9, 2:1, 21:9, or 9:16 standing up. The
window is not held to it: it can be dragged to any shape afterwards, and the
tick in the menu is on whichever shape the image has at the moment, or on none.

The image keeps the number of pixels it had and changes only its shape — or,
when that would not fit on the screen, becomes the largest of that shape that
does. From full screen or a maximised window it comes back to an ordinary
window first, still with the pixels it had, so 16:9 there is the widest 16:9
window the screen holds. The shape is met to the pixel, on a scaled display too:
at 125% one pixel count in five cannot be had, and the size is chosen among
those that can.

What it is for is the render. A position is drawn so that the whole of the
view it holds is in the picture, and a picture of another shape shows more of
the plane on its longer side. So a view framed in the ordinary 4:3 window and
rendered at 1920×1080 has a third more at the sides than was ever on screen;
framed in a 16:9 window, the render is what was seen.

## Antialiasing in linear light

Filters → Antialiasing in linear light, or `-linearaa`. Ordinary antialiasing
averages the sample colours as stored, which darkens edges because the stored
values are not proportional to light. This converts to linear light, averages
there, and converts back, so an edge keeps the brightness of what it is
between.

## Adaptive antialiasing

Render and Render Image have three more choices under Antialiasing:, besides
No and Yes: **Adaptive, up to 16 samples**, **up to 64** and **up to 256**.
With `-render`, `-adaptiveaa 16`, `64` or `256` does the same.

Ordinary antialiasing takes the same number of samples in every pixel, and
memory decides how many: 4×4 only while the enlarged image stays under 15 MB,
which is about 350×350 pixels, so 2×2 at the size of a screen. At 2×2,
highlights and filaments stay grainy, while the smooth parts of the picture
would look the same with a single sample.

Adaptive antialiasing starts from that 2×2 pass, at any size, and looks at it.
A pixel is busy when, among its four samples and the nearest of its
neighbours', a channel spreads over more than 8 codes. Busy pixels are
computed again point by point, through the same function the engine draws a
pixel with, in rounds of 16, 64 and 256 samples. Each round puts one sample in
every equal block of the pixel's square and keeps those of the round before,
so stopping after any round leaves the pixel evenly sampled. A pixel stops
early when another round could not move its colour by a code; the others go on
to the samples asked for. The samples are averaged in linear light when
`-linearaa`, or the menu entry above, is on. The other pixels keep their 2×2.

Memory does not grow with the samples, so there is no size at which it gives
up, and the same position gives the same picture, to the bit, with any number
of threads: where a sample falls is worked out from the pixel, not drawn at
random. The render says how many pixels it took up.

It works on the fractal alone. With another filter or the fast rotation on,
the render stops with a message rather than drawing something else: those
change the picture after the point a sample is computed at. It needs a
truecolor image.

What it costs depends on how much of the picture is busy. A position with a
user formula, rendered at 960×540 on one core, with 37% of its pixels busy:

| Antialiasing | Time | Distance from 64 samples everywhere |
| --- | --- | --- |
| Yes (2×2) | 53 s | 0.027 |
| 16 samples everywhere | 201 s | 0.016 |
| Adaptive, up to 16 samples | 165 s | 0.016 |
| Adaptive, up to 64 samples | 320 s | 0.011 |
| 64 samples everywhere | 700 s | — |

On a picture busy almost everywhere the saving is gone. Another position, at
1920×1080 with 74% of its pixels busy, took 4 min 24 s with Yes, 21 min 44 s
adaptive up to 16 samples and 60 min 41 s up to 64, against 17 min 43 s for 16
samples everywhere. The adaptive pass works pixel by pixel, without the zoom
engine's shortcuts (symmetry, the guessing of solid areas), so when most of the
picture is busy it costs more than sampling everywhere; it still comes out
closer to the reference.

## Languages

View → Set Language switches XaoS to another language, after a restart. Six
are complete: German, Spanish, French, Italian, Portuguese and Russian — the
menus, the dialogs and the messages, the user formula reference, and the OK,
Cancel, file and colour dialogs that come from Qt itself. Those last are now
built in, where they used to be looked for where Qt is installed and in the
system's language whatever had been chosen. The other languages XaoS
inherited go as far as their translators took them, and are English beyond.

In the user formula reference the descriptions are translated and the names
and argument lists are not: they are the syntax a formula is written in.

This guide is translated into the same six languages, beside this file as
`ms-xaos-guide.de.md`, `.es.md`, `.fr.md`, `.it.md`, `.pt.md` and `.ru.md`, and
Help opens the one for the language XaoS is in. Each says which version of
the English guide it was made from; where they differ, this one is the
reference.

## Building

    cmake -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build

Both binaries land in `bin/`. Options:

| | |
| --- | --- |
| `-DQUAD=OFF` | skip the second binary |
| `-DDEEPZOOM=ON` | make the main binary quad, and build no second one |
| `-DDIAG=ON` | also build `XaoS-diag`, which reports overlay and calculation ordering to `xaos-diag.txt` |

`cmake --build build --target deploy` fills `bin/` with the Qt and compiler
runtime so it runs on a machine without Qt.

## Tests

    ctest --test-dir build

351 tests: the formula parser at both precisions, the accuracy of `gamma`,
`lambertw`, `erf` and `randsc` against exact references where any exist, the
iteration loops against recorded checksums, the colouring speed functions
against what they gave before and what they are for, saved positions
round-tripping and every render exiting cleanly, the overlay save/restore, the
undo history, the View dialog's turning and centring, the help reference
against the parser's own table, and the random `poly` of its Utilities tab
against the polynomial written out term by term.

One of them measures speed rather than answers. Timing in nanoseconds would
assert which machine the suite is running on, so it asserts a ratio instead:
what a degradation costs the noise functions, counted in multiplications. It
should be two, one per component, because the size is multiplied by the
degradation once per pass; raising it to the power of the pass instead reads
six or seven and climbs with the iteration limit. The test fails on the two
implementations this one replaced.
