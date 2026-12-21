# Generated candidate visualization

Both live and saved GenomeLoom candidate reports use the same plotting
function. Circular rings remain thin and proportional to the modeled
fragment lengths. Source chromosome colors are unchanged. A strand track
uses a solid gray line for forward occurrences and a dashed teal line
for reverse occurrences. Orange diamonds indicate variant junctions;
small gray circles indicate reference junctions. The linear view unwraps
the closed walk, showing the same closing junction at both ends; a modeled
open walk has no artificial closure.

All occurrence labels are drawn by default. Label positions can move
for legibility; leader lines point to the actual fragment midpoints.
Turn off **Show all fragment labels** for a simpler figure. Tiny segments
are never enlarged. Hover over the exact geometry and consult the fragment
table for all coordinates. SVG export is available using the Plotly toolbar.

## Optional gene annotation

1. Open a generated candidate, either from an indexed BAM workflow or
   from a saved JSON/ZIP report.
2. Expand **Gene annotation (optional)**.
3. Choose GTF (gene rows only) or BED (named intervals, BED3+), and select
   a matching annotation file. Gzip files are supported.
4. Declare the annotation reference assembly and confirm the exact
   reference matches the candidate. For hg19 analyses use GRCh37, not GRCh38.
5. The table shows all overlapping records. Select up to six records to
   overlay exact projected gene pieces on the circular or linear track.
   MYC and PVT1 are preselected only when these names occur in the
   supplied overlapping annotations; no coordinates are built in.

Each selected gene gets a separate colored display lane, with source
and path coordinates and projected orientation in hover. Download the
complete summary and projected pieces from the annotation panel. Exported
tables record the annotation filename, SHA-256, format and declared assembly.
Source and path coordinates are 0-based half-open. GTF start is reduced
by one during parsing; BED coordinates stay unchanged. Chromosome names
must match exactly; no aliases, liftover or reference sequence verification
are performed. Repeated fragment occurrences produce repeated pieces,
but unique reference coverage is counted only once per annotation record.
Full reference coverage does not establish that a gene is intact,
expressed or functional.

The annotation is optional, never used to discover, rank or filter
candidate structures and never changes the graph or its settings. Upload
limits are 64 MiB compressed/file size, 1 GiB decoded, and 150,000 feature
records; use gene-only or regional files for larger annotations.

### Figure layout and identity

The generated circular view reserves a larger plotting area, independent
of the space for the wrapping legend. Legend entries have padded,
consistent widths and an explicit font; particularly long gene names
are abbreviated in the legend while the full name remains in hover and
the annotation table. The legend stays below the plot. SVG remains
available through the Plotly toolbar.

**Include sample and candidate ID in figure title** adds the declared
sample, reference assembly and selected graph-local candidate ID to the
exported figure. Uncheck it for a generic title. Invented examples retain
an explicit invented label in either mode.
