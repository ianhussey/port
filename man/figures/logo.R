# This script draws man/figures/logo.png; run from the package root. The text is
# set in Space Grotesk, an open font. Before drawing, install Space Grotesk.
#
# The side of a ship, seen from the quay: a brass-rimmed porthole in a white
# superstructure, above a navy hull with a red boot-top line at the waterline.
# A porthole is the window you look through to check what is inside, which is
# what port does with a reported correlation table. The glass is left empty and
# dark, as if looking in, with a few glints so that it reads as glass. Ship
# colours: white superstructure, navy hull, antifouling red, buff fittings.

family <- "Space Grotesk"

# rsvg falls back to another font without a word, so check that it finds this
# one: a sample must look different from the same sample in a made-up font
sample_in <- function(family) {
  svg <- sprintf(
    paste(
      '<svg xmlns="http://www.w3.org/2000/svg" width="600" height="120">',
      '<text x="5" y="80" font-size="60" font-family="\'%s\'">Hamburg</text>',
      "</svg>"
    ),
    family
  )
  rsvg::rsvg(charToRaw(svg))
}
stopifnot(
  "rsvg can't find the font" =
    !identical(sample_in(family), sample_in("No Such Font"))
)

superstructure <- "#f5f3ee"
hull <- "#14283f"
border <- "#0a1626"
boot_top <- "#8e2b22"
rim <- "#c9a66b"
rivet <- "#8a6d3b"
glass <- "#0c2a45"
ink <- "#f5f3ee"

pts <- function(x, y) paste(sprintf("%.1f,%.1f", x, y), collapse = " ")
hexs <- pts(
  c(260, 520, 520, 260, 0, 0),
  c(0, 150, 450, 600, 450, 150)
)

# The porthole sits in the upper part of the hex, the waterline below it, and
# the name on the hull underneath
cx <- 260
cy <- 228
r_rim <- 140
r_glass <- 106
waterline <- 398

# An arc of the glass's highlight, from angle a0 to a1 (degrees, clockwise
# from 3 o'clock), at radius r
arc <- function(a0, a1, r, width, opacity) {
  a <- c(a0, a1) * pi / 180
  sprintf(
    paste(
      '<path d="M %.1f %.1f A %.1f %.1f 0 0 1 %.1f %.1f" fill="none"',
      'stroke="white" stroke-opacity="%.2f" stroke-width="%.1f"',
      'stroke-linecap="round"/>'
    ),
    cx + r * cos(a[1]), cy + r * sin(a[1]), r, r,
    cx + r * cos(a[2]), cy + r * sin(a[2]), opacity, width
  )
}

# Eight rivets around the rim, offset so that none sits at the very top
rivet_angle <- (0:7 + 0.5) * pi / 4
rivet_r <- (r_rim + r_glass) / 2

# Light from the upper left: the rim casts a shadow on the top of the glass,
# two faint bands of reflection cross it, and a bright arc and a glint catch
# the light, with a dimmer arc opposite
glass_detail <- c(
  sprintf(
    '<circle cx="%d" cy="%d" r="%d" fill="url(#shade)"/>', cx, cy, r_glass
  ),
  sprintf(
    '<polygon points="%s" fill="white" fill-opacity="%.2f"/>',
    c(
      pts(cx + c(-10, 44, -64, -118), cy + c(-130, -130, 130, 130)),
      pts(cx + c(60, 78, -30, -48), cy + c(-130, -130, 130, 130))
    ),
    c(0.07, 0.06)
  )
)

content <- c(
  # superstructure above the waterline, hull below, red boot-top between
  sprintf(
    '<rect y="%d" width="520" height="%d" fill="%s"/>',
    waterline, 600 - waterline, hull
  ),
  sprintf(
    '<rect y="%d" width="520" height="10" fill="%s"/>',
    waterline - 5, boot_top
  ),
  # the porthole
  sprintf(
    '<circle cx="%d" cy="%d" r="%d" fill="%s"/>', cx, cy, r_rim, rim
  ),
  sprintf(
    '<circle cx="%d" cy="%d" r="%d" fill="%s"/>', cx, cy, r_glass, glass
  ),
  sprintf(
    '<circle cx="%.1f" cy="%.1f" r="6.5" fill="%s"/>',
    cx + rivet_r * cos(rivet_angle), cy + rivet_r * sin(rivet_angle), rivet
  ),
  '<g clip-path="url(#glass)">',
  glass_detail,
  "</g>",
  arc(195, 255, r_glass - 17, 10, 0.55),
  sprintf(
    '<circle cx="%.1f" cy="%.1f" r="5.5" fill="white" fill-opacity="0.55"/>',
    cx + (r_glass - 17) * cos(272 * pi / 180),
    cy + (r_glass - 17) * sin(272 * pi / 180)
  ),
  arc(20, 55, r_glass - 15, 5.5, 0.22),
  # the name, painted on the hull
  sprintf(
    paste(
      '<text x="260" y="%.1f" text-anchor="middle"',
      'font-family="\'%s\'" font-weight="600" letter-spacing="2"',
      'font-size="96" fill="%s">port</text>'
    ),
    470 + 0.25 * 96,
    family,
    ink
  )
)

svg <- c(
  paste(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600"',
    'width="520" height="600">'
  ),
  "<defs>",
  sprintf('<clipPath id="hex"><polygon points="%s"/></clipPath>', hexs),
  sprintf(
    '<clipPath id="glass"><circle cx="%d" cy="%d" r="%d"/></clipPath>',
    cx, cy, r_glass
  ),
  paste(
    '<linearGradient id="shade" x1="0" y1="0" x2="0" y2="1">',
    '<stop offset="0" stop-color="#000" stop-opacity="0.35"/>',
    '<stop offset="0.35" stop-color="#000" stop-opacity="0"/>',
    "</linearGradient>"
  ),
  "</defs>",
  '<g clip-path="url(#hex)">',
  sprintf('<rect width="520" height="600" fill="%s"/>', superstructure),
  content,
  # the clip hides the outer half of the stroke and keeps the corners sharp
  sprintf(
    '<polygon points="%s" fill="none" stroke="%s" stroke-width="42"/>',
    hexs,
    border
  ),
  "</g>",
  "</svg>"
)

# Write logo to disk: logo.png at the size of usethis::use_logo(), which ships
# with the package, and logo-large.png for print, which .Rbuildignore keeps out
svg_path <- tempfile(fileext = ".svg")
writeLines(svg, svg_path)
rsvg::rsvg_png(svg_path, "man/figures/logo.png", width = 240)
rsvg::rsvg_png(svg_path, "man/figures/logo-large.png", width = 1040)
