// forester -- software libraries and applications
// for evolutionary biology and genomics.
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program. If not, see <https://www.gnu.org/licenses/>.
//
// Contact: czmasek at jcvi dot org

package org.forester.archaeopteryx;

import java.util.ArrayList;
import java.util.List;

import org.forester.util.ForesterConstants;

/**
 * The main literature citations for the algorithms implemented in Archaeopteryx, shown by the
 * Help &rarr; References dialog. Kept in one place (one {@link Reference} per algorithm) so adding a new
 * algorithm's citation is a one-line change and a later "make it consistent/pretty" pass edits only this
 * list and {@link #asText()} -- not any call site.
 *
 * <p>Most entries are literature citations; an algorithm with no separate publication (e.g. representative-tip
 * selection) carries a short prose description of the method instead.
 */
final class AlgorithmReferences {

    /** One algorithm and its main citation (or, for an unpublished method, a short description). */
    record Reference(String algorithm, String citation) {}

    static List<Reference> all() {
        final List<Reference> refs = new ArrayList<>();
        refs.add( new Reference( "MAD rooting (Tools → MAD-Root)",
                "Tria FDK, Landan G, Dagan T (2017): \"Phylogenetic rooting using minimal ancestor deviation\", "
                        + "Nature Ecology & Evolution 1:0193." ) );
        refs.add( new Reference( "Midpoint rooting (Tools → Midpoint-Root)",
                "Farris JS (1972): \"Estimating Phylogenetic Trees from Distance Matrices\", "
                        + "The American Naturalist 106(951):645–668." ) );
        refs.add( new Reference( "Gene tree / species tree reconciliation (Analysis → GSDI, GSDIR)",
                "Zmasek CM, Eddy SR (2001): \"A simple algorithm to infer gene duplication and speciation events "
                        + "on a gene tree\", Bioinformatics 17(9):821–828." ) );
        refs.add( new Reference( "Reconciliation using the NCBI taxonomy (Analysis → Infer Duplications & Speciations using NCBI taxonomy)",
                "Runs the same GSDIR reconciliation (Zmasek & Eddy 2001, above), but builds the species tree "
                        + "AUTOMATICALLY from the NCBI taxonomy of the gene tree's tips instead of requiring a curated "
                        + "species tree: each tip's taxonomic lineage is resolved and the lineages are merged into an "
                        + "induced Linnaean taxonomy tree, which GSDIR then re-roots to minimise duplications. This is "
                        + "APPROXIMATE — the NCBI taxonomy is a curated classification, not a phylogeny (its internal "
                        + "nodes and polytomies need not match true species divergences), so inferred duplication/speciation "
                        + "events are only as accurate as that classification. Taxonomy from Schoch CL, Ciufo S, Domrachev M, "
                        + "et al. (2020): \"NCBI Taxonomy: a comprehensive update on curation, resources and tools\", "
                        + "Database (Oxford) 2020:baaa062. (implemented in Archaeopteryx)" ) );
        refs.add( new Reference( "Representative-tip selection / sequence clustering (Tools → Select Representative Tips)",
                "Reduces redundancy by grouping tips that are close in patristic (tree) distance and keeping one "
                        + "representative per group, either within a distance cutoff or down to a target count. The "
                        + "representative kept is the group's medoid (most central) or longest-branch (most divergent) "
                        + "tip, and selected or found tips can be protected from removal (implemented in Archaeopteryx)." ) );
        refs.add( new Reference( "Tanglegram auto-untangle / crossing minimisation (Analysis → Create Tanglegram → Auto-untangle)",
                "Reorders the two trees of a tanglegram by rotating clades (reversing the child order at internal "
                        + "nodes -- a topology-preserving operation) to reduce the number of crossing connectors "
                        + "between their matched tips. Archaeopteryx uses a barycentre heuristic -- each clade's "
                        + "children are ordered by the mean vertical position of the tips they link to in the other "
                        + "tree -- applied alternately to both trees and iterated to convergence, combined with random "
                        + "restarts, keeping the arrangement with the fewest crossings (it never increases the "
                        + "crossing count). Minimising the crossings of a tanglegram is NP-hard, so this is a heuristic "
                        + "(implemented in Archaeopteryx). Barycentre crossing-reduction heuristic: Sugiyama K, Tagawa "
                        + "S, Toda M (1981): \"Methods for visual understanding of hierarchical system structures\", "
                        + "IEEE Transactions on Systems, Man, and Cybernetics 11(2):109–125. Tanglegram layout and "
                        + "crossing minimisation: Scornavacca C, Zickmann F, Huson DH (2011): \"Tanglegrams for rooted "
                        + "phylogenetic trees and networks\", Bioinformatics 27(13):i248–i256." ) );
        refs.add( new Reference( "Tanglegram entanglement / congruence score (Analysis → Create Tanglegram)",
                "A size-normalised measure, in [0,1], of how tangled a tanglegram's tip-to-tip connectors are: 0 means "
                        + "the two leaf orderings agree perfectly (no crossings), 1 means they are fully reversed. Two "
                        + "connectors cross exactly when their matched tips are in the opposite vertical order in the two "
                        + "trees, so the total number of crossings is the number of DISCORDANT tip pairs — an inversion "
                        + "count, equal to the Kendall rank-correlation (tau) distance between the two leaf orderings. "
                        + "Archaeopteryx divides this crossing count by the maximum possible number of pairs, n(n−1)/2, so "
                        + "the score is comparable across trees of different sizes, and computes it in O(n log n) via a "
                        + "counting merge sort (implemented in Archaeopteryx). Rank-correlation (concordant/discordant "
                        + "pairs) basis: Kendall MG (1938): \"A New Measure of Rank Correlation\", Biometrika 30(1–2):81–93. "
                        + "Tanglegram crossings as a measure of tree congruence: Scornavacca C, Zickmann F, Huson DH "
                        + "(2011): \"Tanglegrams for rooted phylogenetic trees and networks\", Bioinformatics 27(13):i248–"
                        + "i256. A related, leaf-position-based entanglement measure is implemented in the dendextend R "
                        + "package: Galili T (2015): \"dendextend: an R package for visualizing, adjusting and comparing "
                        + "trees of hierarchical clustering\", Bioinformatics 31(22):3718–3720." ) );
        refs.add( new Reference( "Geologic time axis (Settings → Overlays → Time Axis → Geologic)",
                "Draws the international geologic time scale beneath a dated (time-calibrated) tree as coloured, "
                        + "named interval bands (System/Period over Series/Epoch), so a node's position along the "
                        + "branch-length (= time) axis can be read directly against the named geologic intervals. The "
                        + "interval boundaries, names, and official colours are those of the International "
                        + "Chronostratigraphic Chart of the International Commission on Stratigraphy (ICS / IUGS), "
                        + "www.stratigraphy.org. " + GeologicTimeScale.REFERENCE ) );
        refs.add( new Reference( "Fossil range bars (Settings → Overlays → Data Overlays → Fossil Range Bars)",
                "On a dated (time-calibrated) tree, draws a stratigraphic-range bar at each fossil tip spanning its "
                        + "observed duration -- from its First Appearance Datum (FAD, oldest occurrence) to its Last "
                        + "Appearance Datum (LAD, youngest occurrence), read from the tip's phyloXML date min/max. The "
                        + "convention of plotting taxon stratigraphic ranges against a time-calibrated phylogeny follows "
                        + "the strap R package: Bell MA, Lloyd GT (2015): \"strap: an R package for plotting phylogenies "
                        + "against stratigraphy and assessing their stratigraphic congruence\", Palaeontology 58(2):379–389." ) );
        refs.add( new Reference( "Sequence-alignment display (Settings → Overlays → Sequence Alignment; File → Load Alignment)",
                "Draws a multiple sequence alignment beside the tree as coloured residue cells, one row per tip. Amino "
                        + "acids are coloured by a fixed physico-chemical (Zappo-style) scheme -- aliphatic / aromatic / "
                        + "positive / negative / hydrophilic / conformationally-special / cysteine; nucleotides by the "
                        + "standard A/C/G/T(U) convention; gaps are left blank. The residue-colouring conventions follow "
                        + "Jalview: Waterhouse AM, Procter JB, Martin DMA, Clamp M, Barton GJ (2009): \"Jalview Version 2 "
                        + "-- a multiple sequence alignment editor and analysis workbench\", Bioinformatics 25(9):1189–1191." ) );
        refs.add( new Reference( "Alignment conservation / consensus track (Settings → Overlays → Conservation track)",
                "A bar per alignment column under the alignment display, with the column's consensus residue beneath "
                        + "it. The consensus is the most common NON-gap residue (ties resolve to the alphabetically "
                        + "first, so a figure is reproducible). The track offers three choices: two BAR measures, "
                        + "both on [0,1], and a SEQUENCE LOGO that draws the second of them as letters. All three are "
                        + "scored over ALL the tips of the tree shown, those in collapsed clades too: entering a "
                        + "subtree re-scores the profile for its own sequences, collapsing a clade does not.\n"
                        + "CONSENSUS IDENTITY: the fraction of ROWS carrying the consensus residue. Gaps count in the "
                        + "denominator, so a column that is half gaps cannot exceed 0.5.\n"
                        + "INFORMATION CONTENT: the sequence-logo measure, (log2(K) - H) / log2(K), where H is the "
                        + "Shannon entropy of the residues observed in the column and K is the alphabet size (4 for "
                        + "nucleotide, 20 for amino acid), multiplied by the non-gap fraction so gaps cost the same as "
                        + "they do for identity. Unlike identity it separates a column split evenly between two "
                        + "residues from one split four ways, though both have the same majority fraction. Ambiguity "
                        + "codes are counted as ordinary distinct symbols, so a column full of them scores LOW rather "
                        + "than being treated as conserved.\n"
                        + "SEQUENCE LOGO: the same information content drawn as a stack of letters instead of a bar "
                        + "-- one stack per column, each letter's height its share of that column's information, the "
                        + "most frequent residue on top. No small-sample correction is applied: over the handful of "
                        + "tips a subtree can leave, it would exceed the maximum information and blank every column. "
                        + "A conserved but half-gapped column is drawn at FULL conservation and HALF height; an "
                        + "all-gap column draws nothing at all.\n"
                        + "Shannon entropy: Shannon CE (1948): \"A Mathematical Theory of Communication\", Bell System "
                        + "Technical Journal 27(3):379–423 and 27(4):623–656. Information content of an alignment "
                        + "column as displayed here: Schneider TD, Stephens RM (1990): \"Sequence logos: a new way to "
                        + "display consensus sequences\", Nucleic Acids Research 18(20):6097–6100. For a survey of "
                        + "conservation scores and their trade-offs: Valdar WSJ (2002): \"Scoring residue "
                        + "conservation\", Proteins 48(2):227–241.\n"
                        + "NOTE: this is deliberately NOT the physico-chemical property score Jalview labels "
                        + "\"Conservation\" (Livingstone CD, Barton GJ (1993): \"Protein sequence alignments: a strategy "
                        + "for the hierarchical analysis of residue conservation\", CABIOS 9(6):745–756), which is "
                        + "defined for amino acids only; this display serves nucleotide alignments equally." ) );
        refs.add( new Reference( "Residue hydropathy in the alignment readout (hover a residue in the alignment display)",
                "Hovering a residue of the alignment display reports its alignment column, its number within that "
                        + "sequence's own ungapped residues, its full name and physico-chemical class, and -- for an "
                        + "amino acid -- its HYDROPATHY INDEX on the Kyte-Doolittle scale. That scale assigns each of "
                        + "the 20 standard amino acids a value from +4.5 (isoleucine, most hydrophobic) to -4.5 "
                        + "(arginine, most hydrophilic), derived from water-vapour transfer free energies and interior/"
                        + "exterior residue distributions in known protein structures. No value is reported for a gap, "
                        + "an ambiguity code (B, X, Z) or a non-standard residue, because the scale defines none. "
                        + "Kyte J, Doolittle RF (1982): \"A simple method for displaying the hydropathic character of a "
                        + "protein\", Journal of Molecular Biology 157(1):105-132, doi:10.1016/0022-2836(82)90515-0." ) );
        refs.add( new Reference( "Clustered matrix column order (View → Order Matrix Columns → Clustered)",
                "Orders a heat-map matrix's columns so that columns whose values agree across the tips sit together: "
                        + "complete-linkage hierarchical clustering on Euclidean distance, the default of R's pheatmap, "
                        + "heatmap.2 and ComplexHeatmap. A tip missing either value is left out of that pair and the "
                        + "squared sum scaled up by tips / used (R's dist() convention), never read as 0; the column "
                        + "order is the one R's hclust(method = \"complete\") gives. Complete linkage: Sørensen T (1948): "
                        + "\"A method of establishing groups of equal amplitude in plant sociology based on similarity "
                        + "of species content and its application to analyses of the vegetation on Danish commons\", "
                        + "Biologiske Skrifter 5(4):1-34. The clustered heat map: Eisen MB, Spellman PT, Brown PO, "
                        + "Botstein D (1998): \"Cluster analysis and display of genome-wide expression patterns\", "
                        + "PNAS 95(25):14863-14868, doi:10.1073/pnas.95.25.14863." ) );
        refs.add( new Reference( "Matrix column order ignoring shared absence (View → Order Matrix Columns → "
                + "Clustered (ignoring shared absence))",
                "The same complete-linkage clustering of a heat-map matrix's columns, read from the Bray-Curtis "
                        + "dissimilarity instead of Euclidean distance: sum|x-y| / sum(x+y) over the tips where both "
                        + "columns have a value (pairwise deletion, the default of R vegan's vegdist). Euclidean "
                        + "distance has the double-zero problem -- two genes both ABSENT from the same strains count "
                        + "as agreeing there, so on a sparse pan-genome rare genes cluster together merely for being "
                        + "rare. Bray-Curtis drops a tip where both columns are 0 rather than scoring it as agreement, "
                        + "and on 0/1 data is exactly the Sørensen-Dice dissimilarity. It is a dissimilarity, not a "
                        + "metric (no triangle inequality), and is meant for values that are 0 or more. "
                        + "Bray JR, Curtis JT (1957): \"An ordination of the upland forest communities of southern "
                        + "Wisconsin\", Ecological Monographs 27(4):325-349, doi:10.2307/1942268." ) );
        refs.add( new Reference( "Node age bars / spindles (HPD) (Settings → Overlays → Data Overlays)",
                "On a dated (time-calibrated) phylogram, draws each internal node's divergence-time uncertainty from its "
                        + "phyloXML date -- the point estimate (median/mean height) and the 95% Highest Posterior Density "
                        + "(HPD) interval (min/max), as produced by Bayesian MCMC dating (e.g. BEAST / TreeAnnotator "
                        + "height_95%_HPD). \"Node age shape\" selects the rendering: a flat BAR spanning the interval (the "
                        + "FigTree \"node bars\" convention), or a SPINDLE -- a tapered lens peaking at the point estimate "
                        + "and narrowing to zero at the HPD bounds, so the position of the estimate WITHIN its interval "
                        + "(the skew) is visible. NOTE: the spindle is a SCHEMATIC of the summarised uncertainty (the point "
                        + "estimate + the 95% HPD), NOT the raw posterior density -- a summary (MCC) tree does not carry "
                        + "the per-node posterior sample. Source of the dated ages and HPD intervals: Suchard MA, Lemey P, "
                        + "Baele G, Ayres DL, Drummond AJ, Rambaut A (2018): \"Bayesian phylogenetic and phylodynamic data "
                        + "integration using BEAST 1.10\", Virus Evolution 4(1):vey016. The node-bars visualisation "
                        + "convention is that of FigTree (A. Rambaut, http://tree.bio.ed.ac.uk/software/figtree/)." ) );
        refs.add( new Reference( "Broken / truncated long branches (Settings → Layout → Break Long Branches)",
                "A DISPLAY-ONLY option for phylograms in which one branch is so much longer than the rest (a distant "
                        + "outgroup, a fast-evolving lineage) that it squashes the informative part of the tree to an "
                        + "unreadable sliver. Such a branch is drawn shortened (capped) and marked with an axis-break "
                        + "glyph -- the tree analogue of a broken/scale-break axis in a chart -- and the horizontal (depth) "
                        + "scale is re-derived from the capped tree height so the remaining branches reclaim the freed "
                        + "width. The underlying data is never altered: the true branch length is still shown as its "
                        + "numeric label. A branch is treated as \"long\" when its length exceeds a fixed multiple (8x) of "
                        + "the MEDIAN of the tree's strictly-positive branch lengths -- a robust threshold, unaffected by "
                        + "the single outlier being detected or by the many zero-length branches of a polytomy-heavy tree. "
                        + "This is a graphical convention, not an inference algorithm; it changes only how the tree "
                        + "is drawn." ) );
        refs.add( new Reference( "Auspice / Nextstrain JSON import (File → Open… → .json)",
                "Reads an Auspice / Nextstrain v2 dataset (dataset.json) -- the interchange format for dated, "
                        + "annotated pathogen phylogenies -- into Archaeopteryx's native model: node dates (num_date) and "
                        + "their confidence intervals become the calendar time axis + node-age spindles, the cumulative "
                        + "divergence (div) drives an in-app time/divergence branch-length toggle (the \"Branch lengths\" "
                        + "control), and each discrete trait (country, region, "
                        + "clade_membership, host, ...) becomes a colourable/searchable metadata field whose per-node "
                        + "confidence drives the ancestral-state pies. The map, entropy, and frequencies panels are not "
                        + "imported (Archaeopteryx is a tree viewer). Nextstrain / Auspice: Hadfield J, Megill C, Bell SM, "
                        + "Huddleston J, Potter B, Callender C, Sagulenko P, Bedford T, Neher RA (2018): \"Nextstrain: "
                        + "real-time tracking of pathogen evolution\", Bioinformatics 34(23):4121–4123." ) );
        refs.add( new Reference( "GTDB taxonomy import (File → Import GTDB Taxonomy)",
                "Reads a GTDB-Tk-style classification table (a tip-name column + a GTDB lineage column, "
                        + "d__Bacteria;p__…;g__…;s__…) and writes the genome-based bacterial/archaeal taxonomy onto the "
                        + "matching tips: each of the seven standardized ranks (domain/phylum/class/order/family/genus/"
                        + "species) becomes a categorical gtdb:<rank> metadata field -- so Color by / Metadata Fields / "
                        + "search work at any rank -- plus a taxonomy at the most specific rank. Entirely offline; no "
                        + "network lookup. GTDB (Genome Taxonomy Database): Parks DH, Chuvochina M, Rinke C, Mussig AJ, "
                        + "Chaumeil P-A, Hugenholtz P (2022): \"GTDB: an ongoing census of bacterial and archaeal "
                        + "diversity through a phylogenetically consistent, rank normalized and complete genome-based "
                        + "taxonomy\", Nucleic Acids Research 50(D1):D785–D794. The classification tables are produced by "
                        + "GTDB-Tk: Chaumeil P-A, Mussig AJ, Hugenholtz P, Parks DH (2020): \"GTDB-Tk: a toolkit to "
                        + "classify genomes with the Genome Taxonomy Database\", Bioinformatics 36(6):1925–1927." ) );
        refs.add( new Reference( "phyloXML (file format)", ForesterConstants.PHYLO_XML_REFERENCE ) );
        return refs;
    }

    /** The references as grouped, human-readable text for the dialog: each algorithm, then its citation. */
    static String asText() {
        final StringBuilder sb = new StringBuilder();
        sb.append( "Main citations for the algorithms implemented in Archaeopteryx.\n\n" );
        for ( final Reference r : all() ) {
            sb.append( r.algorithm() ).append( ":\n    " ).append( r.citation() ).append( "\n\n" );
        }
        return sb.toString().stripTrailing();
    }

    private AlgorithmReferences() {
    }
}
