# Axis geometry: coordinates, sign, band and zones

How a profile turns a line of vertices into coordinates, which molecules it keeps, and what the zone ROI files hold.
Both tools use the same code for this; this page is what you need to draw an axis and to describe it in a
caption.

## 1. Coordinates s and d

- The axis is a line of vertices P0, P1, .., Pn in µm, in the Dataset's frame (y up, as CartoScope shows it).
- Each molecule is placed on its nearest point of the line.
  - `s` = the distance along the line from P0 to that point (µm). `s` runs from 0 at P0 to the axis length at Pn.
  - `d` = the signed distance from the molecule to that point (µm).
- The first vertex is the reference end: put it where the comparison starts (unaffected tissue, the surface, the
  lesion core). Reversing the vertices flips `s`; it also flips the sign of `d`.

## 2. Sign of d

- **d > 0 is LEFT of the direction of travel P0 → Pn in the y-up view** (CartoScope).
- Map images are drawn y-down (row 0 = the smallest y), a mirror image of that view, so in such an image d > 0
  appears on the **RIGHT** of the direction of travel. An image drawn y-up matches CartoScope again.
- Check it on one point when the side matters (basal against surface, inside against outside a curve): take the axis
  P0 = (0, 0), P1 = (100, 0) (travelling +x). A molecule at (50, 10) has s = 50 and d = +10 (above the line in the
  y-up view, below it in a y-down image). In a real Sample, take a point on the side you care about, read its
  coordinates from the map's sidecar, and see which sign it gets.
- A one-sided window uses the same sign: the window 0 to 100 keeps only the left side (y-up), for example the
  tissue side of an axis drawn along a surface.
- The table by position and distance, and its heatmap, use the same sign ("left of the axis").

## 3. The band: ends, corners, folds

- Kept molecules: DMIN ≤ d ≤ DMAX (a band of half-width B is −B to B), inside the ROIs when given, and with the
  most probable label in the chosen labels for every mask. Only the box around the band is read.
- **Flat ends:** a molecule whose nearest point is an end vertex reached from beyond the end (before P0 or after
  Pn) is dropped. The band does not wrap round its ends.
- **Corners:** on the outer side of a bend the nearest point is the vertex itself, so the band has a round wedge
  there; on the inner side the nearer segment wins, and the two sides meet on the bisector. At a tight bend the two
  sides of the band can meet.
- **Folds:** when the band is wider than the radius of a bend, or the axis comes back near itself, molecules go to
  whichever part of the axis is nearest, which is not always the part you meant. Keep vertices further apart than
  the band's half-width and bends gentle. A sampled check notes a fold; the outlines are approximate there.
- The band's outline is written as a CartoScope ROI file. Draw it on a map and look at it before reading any curve.

## 4. Bins

- Bins of the chosen width along `s` from 0; the last bin may be shorter (it ends at the axis length).
- Bins along `d` (from DMIN) give the table by position and distance.
- Per bin: the molecules (`bin_count`), the labelled mass per layer, then per label `mass`, `fraction` (of the
  labelled mass), `per1k` (per 1000 molecules of the bin), `n_molecules` (most probable label) and `coverage`.

## 5. Zones

- Zone positions S0, S1, .., end cut the band into zones [S0, S1), [S1, S2), ..; `end` is the axis length.
- A zone's outline holds the points whose nearest axis point has s in [s0, s1) and d in [DMIN, DMAX]: the band
  between the two positions, round on the outer side of a bend inside the zone, along the bisector on the inner
  side; a position may sit on a bent vertex. Exact unless the band folds (noted).
- The composition of the zone files therefore holds the band's molecules zone by zone.
- **Masks are not in the zone files.** A mask is a rule per molecule (the most probable label in a set); an outline
  cannot hold it. A zone file selects the band only. When the profile was masked, restrict the zone analysis in the
  same way where the test allows it (tests within each factor or label), and say so.
- Put zone positions on multiples of the bin width, so a zone is a whole number of bins and the sums of the profile
  table per zone equal the zone composition.
- Outputs: one file with all zones (one ROI per zone), one file per zone (for tests that take one region per side),
  and a table of the zones (zone, s_start, s_end, d_min, d_max, area_um2, n_molecules, count, file). The ROI files
  carry the Dataset's Catalog id, so CartoScope accepts them.

## 6. Axes traced from a factor mask

- The mask is the hexagons whose most probable factor is one of the chosen factors (or whose probabilities over them
  reach a floor). Pieces of the mask closer than a link distance are joined; through each piece with at least the
  smallest number of hexagons the longest path is traced. Chains are numbered longest first, per link distance.
- Picking chains takes them in the order given (each later chain turned to start at its end nearer the previous
  one; the gap between them bridged by a straight segment) and writes one LineString in µm with a figure beside it.
- A traced axis follows the mask's centre line. It is still a choice (link distance, chains, direction): keep the
  axis file and look at the band on the map as for an axis drawn by hand.

## 7. Curved bands (installed command)

- From a centre and an angle range (degrees counter-clockwise from +x in the y-up view), the band's inner and outer
  boundaries are found per angle bin as quantiles of the band molecules' radius, smoothed over 5 bins.
- Every band molecule gets a relative depth (0 = outer surface, 1 = inner surface) and a position along the band's
  mid-line (µm from the first angle).
- Draw the band's boundaries on a map before reading depth curves; a centre placed off the centre of curvature makes
  the depth uneven along the arc.
