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
                "Farris JS (1972): \"Estimating Phylogenetic Trees from Distance Matrices\", The American "
                        + "Naturalist 106(951):645–668." ) );
        refs.add( new Reference( "Best clock root (Tools → Best Clock Root)",
                "On a divergence tree whose tips are dated, places the root where the clock plot's own "
                        + "root-to-tip regression has the least residual sum of squares, among the positions at which "
                        + "the rate is positive (implemented in Archaeopteryx). Root-to-tip regression as a test of "
                        + "clock-like signal: Rambaut A, Lam TT, Max Carvalho L, Pybus OG (2016): \"Exploring the "
                        + "temporal structure of heterochronous sequences using TempEst (formerly Path-O-Gen)\", Virus "
                        + "Evolution 2(1):vew007." ) );
        refs.add( new Reference( "Gene tree / species tree reconciliation (Analysis → GSDI, GSDIR)",
                "Zmasek CM, Eddy SR (2001): \"A simple algorithm to infer gene duplication and speciation "
                        + "events on a gene tree\", Bioinformatics 17(9):821–828." ) );
        refs.add( new Reference( "Reconciliation using the NCBI taxonomy (Analysis → Infer Duplications & Speciations (using "
                + "NCBI taxonomy))",
                "The GSDIR reconciliation (Zmasek & Eddy 2001, above) with a species tree built from the NCBI "
                        + "taxonomy of the gene tree's tips instead of a curated one. APPROXIMATE: the NCBI taxonomy is "
                        + "a classification, not a phylogeny, so the inferred events are only as accurate as it is. "
                        + "Schoch CL, Ciufo S, Domrachev M, et al. (2020): \"NCBI Taxonomy: a comprehensive update on "
                        + "curation, resources and tools\", Database (Oxford) 2020:baaa062." ) );
        refs.add( new Reference( "Representative-tip selection (Tools → Select Representative Tips)",
                "Groups tips that are close in patristic (tree) distance and keeps one per group, within a "
                        + "distance cutoff or down to a target count: the group's medoid (most central) or its "
                        + "longest-branch (most divergent) tip. Selected or found tips can be protected from removal "
                        + "(implemented in Archaeopteryx)." ) );
        refs.add( new Reference( "Tanglegram auto-untangle (Analysis → Create Tanglegram → Auto-untangle)",
                "Rotates clades (which leaves both topologies unchanged) to reduce the crossings between the "
                        + "matched tips of the two trees. A barycentre heuristic -- each clade's children ordered by "
                        + "the mean position of the tips they link to in the other tree -- is applied to both trees in "
                        + "turn until it settles, with random restarts; the arrangement with the fewest crossings is "
                        + "kept. Minimising the crossings is NP-hard, so this is a heuristic (implemented in "
                        + "Archaeopteryx). Sugiyama K, Tagawa S, Toda M (1981): \"Methods for visual understanding of "
                        + "hierarchical system structures\", IEEE Transactions on Systems, Man, and Cybernetics "
                        + "11(2):109–125. Scornavacca C, Zickmann F, Huson DH (2011): \"Tanglegrams for rooted "
                        + "phylogenetic trees and networks\", Bioinformatics 27(13):i248–i256." ) );
        refs.add( new Reference( "Tanglegram entanglement score (Analysis → Create Tanglegram)",
                "The number of crossing connectors divided by the most there can be, n(n−1)/2: 0 when the two "
                        + "leaf orders agree, 1 when one is the reverse of the other. Two connectors cross exactly when "
                        + "their tips stand in opposite order in the two trees, so the count is the number of "
                        + "discordant tip pairs -- the Kendall tau distance between the two orders (implemented in "
                        + "Archaeopteryx). Kendall MG (1938): \"A New Measure of Rank Correlation\", Biometrika "
                        + "30(1–2):81–93. Scornavacca C, Zickmann F, Huson DH (2011), above." ) );
        refs.add( new Reference( "Geologic time axis (Settings → Overlays → Time Axis → Geologic)",
                "Draws the international geologic time scale under a time tree as coloured, named bands "
                        + "(System/Period over Series/Epoch). Boundaries, names and colours are those of the "
                        + "International Chronostratigraphic Chart of the International Commission on Stratigraphy (ICS "
                        + "/ IUGS), www.stratigraphy.org. " + GeologicTimeScale.REFERENCE ) );
        refs.add( new Reference( "Fossil range bars (Settings → Overlays → Data Overlays → Fossil Range Bars)",
                "On a time tree, a bar at each fossil tip from its First Appearance Datum (FAD, oldest "
                        + "occurrence) to its Last Appearance Datum (LAD, youngest occurrence), read from the tip's "
                        + "phyloXML date minimum and maximum. The convention follows the strap R package: Bell MA, "
                        + "Lloyd GT (2015): \"strap: an R package for plotting phylogenies against stratigraphy and "
                        + "assessing their stratigraphic congruence\", Palaeontology 58(2):379–389." ) );
        refs.add( new Reference( "Sequence-alignment display (Settings → Overlays → Sequence Alignment; File → Load Alignment)",
                "Draws a multiple sequence alignment beside the tree as coloured residue cells, one row per "
                        + "tip. Amino acids are coloured by a fixed physico-chemical (Zappo-style) scheme, nucleotides "
                        + "by the standard A/C/G/T(U) convention; gaps are left blank. The colouring conventions follow "
                        + "Jalview: Waterhouse AM, Procter JB, Martin DMA, Clamp M, Barton GJ (2009): \"Jalview Version "
                        + "2 -- a multiple sequence alignment editor and analysis workbench\", Bioinformatics "
                        + "25(9):1189–1191." ) );
        refs.add( new Reference( "Alignment conservation / consensus track (Settings → Overlays → Conservation track)",
                "A bar per alignment column under the alignment, with the column's consensus residue beneath "
                        + "it: the most common NON-gap residue (ties go to the alphabetically first). Three measures, "
                        + "each scored over ALL the tips of the tree shown, those in collapsed clades too (a subtree "
                        + "view scores its own sequences).\nCONSENSUS IDENTITY: the fraction of ROWS carrying the "
                        + "consensus residue. Gaps count in the denominator, so a column that is half gaps cannot "
                        + "exceed 0.5.\nINFORMATION CONTENT: (log2(K) - H) / log2(K), where H is the Shannon entropy of "
                        + "the residues in the column and K the alphabet size (4 for nucleotides, 20 for amino acids), "
                        + "multiplied by the non-gap fraction. Unlike identity it tells a column split between two "
                        + "residues from one split four ways. Ambiguity codes count as ordinary distinct "
                        + "symbols.\nSEQUENCE LOGO: the same information content drawn as a stack of letters, each "
                        + "letter's height its share of the column's information, the most frequent on top. No "
                        + "small-sample correction is applied. A conserved but half-gapped column is drawn at half "
                        + "height; an all-gap column draws nothing.\nShannon CE (1948): \"A Mathematical Theory of "
                        + "Communication\", Bell System Technical Journal 27(3):379–423 and 27(4):623–656. Schneider TD, "
                        + "Stephens RM (1990): \"Sequence logos: a new way to display consensus sequences\", Nucleic "
                        + "Acids Research 18(20):6097–6100. A survey of conservation scores: Valdar WSJ (2002): "
                        + "\"Scoring residue conservation\", Proteins 48(2):227–241." ) );
        refs.add( new Reference( "Residue hydropathy in the alignment readout (hover a residue in the alignment display)",
                "For an amino acid, the hover readout gives the HYDROPATHY INDEX on the Kyte-Doolittle scale: "
                        + "from +4.5 (isoleucine, most hydrophobic) to -4.5 (arginine, most hydrophilic). No value is "
                        + "given for a gap, an ambiguity code (B, X, Z) or a non-standard residue: the scale defines "
                        + "none. Kyte J, Doolittle RF (1982): \"A simple method for displaying the hydropathic character "
                        + "of a protein\", Journal of Molecular Biology 157(1):105-132, "
                        + "doi:10.1016/0022-2836(82)90515-0." ) );
        refs.add( new Reference( "Clustered matrix column order (View → Order Matrix Columns → Clustered)",
                "Orders a heat-map matrix's columns so that columns whose values agree across the tips sit "
                        + "together: complete-linkage hierarchical clustering on Euclidean distance, in the column "
                        + "order R's hclust(method = \"complete\") gives. A tip missing either value is left out of that "
                        + "pair and the squared sum scaled up by tips / used (R's dist() convention), never read as 0. "
                        + "Complete linkage: Sørensen T (1948): \"A method of establishing groups of equal amplitude in "
                        + "plant sociology based on similarity of species content and its application to analyses of "
                        + "the vegetation on Danish commons\", Biologiske Skrifter 5(4):1-34. The clustered heat map: "
                        + "Eisen MB, Spellman PT, Brown PO, Botstein D (1998): \"Cluster analysis and display of "
                        + "genome-wide expression patterns\", PNAS 95(25):14863-14868, doi:10.1073/pnas.95.25.14863." ) );
        refs.add( new Reference( "Matrix column order ignoring shared absence (View → Order Matrix Columns → Clustered "
                + "(ignoring shared absence))",
                "The same complete-linkage clustering on the Bray-Curtis dissimilarity, sum|x-y| / sum(x+y) "
                        + "over the tips where both columns have a value. Euclidean distance has the double-zero "
                        + "problem: two genes both ABSENT from the same strains count as agreeing there, so on a sparse "
                        + "pan-genome rare genes cluster together for being rare. Bray-Curtis leaves out a tip where "
                        + "both columns are 0; on 0/1 data it is the Sørensen-Dice dissimilarity. It is meant for "
                        + "values of 0 or more. Bray JR, Curtis JT (1957): \"An ordination of the upland forest "
                        + "communities of southern Wisconsin\", Ecological Monographs 27(4):325-349, "
                        + "doi:10.2307/1942268." ) );
        refs.add( new Reference( "Node age bars / spindles (HPD) (Settings → Overlays → Data Overlays)",
                "On a time tree drawn as a phylogram, shows each internal node's age uncertainty from its "
                        + "phyloXML date: the point estimate and the 95% Highest Posterior Density (HPD) interval "
                        + "(minimum / maximum), as written by Bayesian dating (e.g. BEAST / TreeAnnotator "
                        + "height_95%_HPD). \"Node age shape\" draws it as a flat BAR over the interval (the FigTree "
                        + "\"node bars\" convention) or a SPINDLE that peaks at the point estimate and narrows to nothing "
                        + "at the bounds. The spindle is a SCHEMATIC of the summary (estimate + interval), not the "
                        + "posterior density. Suchard MA, Lemey P, Baele G, Ayres DL, Drummond AJ, Rambaut A (2018): "
                        + "\"Bayesian phylogenetic and phylodynamic data integration using BEAST 1.10\", Virus Evolution "
                        + "4(1):vey016. Node bars: FigTree (A. Rambaut, http://tree.bio.ed.ac.uk/software/figtree/)." ) );
        refs.add( new Reference( "Broken long branches (Settings → Layout → Break Long Branches)",
                "DISPLAY ONLY. On a phylogram, a branch longer than 8 times the MEDIAN of the tree's "
                        + "strictly-positive branch lengths is drawn shortened and marked with an axis-break glyph, and "
                        + "the rest of the tree takes the freed width. The data is not changed: the branch's label "
                        + "still gives its true length." ) );
        refs.add( new Reference( "Auspice / Nextstrain JSON import (File → Open… → .json)",
                "Reads an Auspice / Nextstrain v2 dataset (dataset.json): node dates (num_date) and their "
                        + "confidence intervals become dates on a calendar time axis, the divergence (div) gives the "
                        + "Time | Div choice of branch lengths, each trait (country, region, clade_membership, host, "
                        + "...) becomes a metadata field whose per-node confidence draws the ancestral-state pies, and "
                        + "each mutation on a branch becomes a branch event. The map, entropy and frequencies panels "
                        + "are not read. Hadfield J, Megill C, Bell SM, Huddleston J, Potter B, Callender C, Sagulenko "
                        + "P, Bedford T, Neher RA (2018): \"Nextstrain: real-time tracking of pathogen evolution\", "
                        + "Bioinformatics 34(23):4121–4123." ) );
        refs.add( new Reference( "GTDB taxonomy import (File → Import GTDB Taxonomy)",
                "Reads a GTDB-Tk classification table (a tip-name column and a GTDB lineage column, "
                        + "d__Bacteria;p__…;g__…;s__…) and writes the genome-based taxonomy onto the matching tips: "
                        + "each of the seven ranks becomes a gtdb:<rank> metadata field, plus a taxonomy at the most "
                        + "specific rank. Offline. Parks DH, Chuvochina M, Rinke C, Mussig AJ, Chaumeil P-A, Hugenholtz "
                        + "P (2022): \"GTDB: an ongoing census of bacterial and archaeal diversity through a "
                        + "phylogenetically consistent, rank normalized and complete genome-based taxonomy\", Nucleic "
                        + "Acids Research 50(D1):D785–D794. GTDB-Tk: Chaumeil P-A, Mussig AJ, Hugenholtz P, Parks DH "
                        + "(2020): \"GTDB-Tk: a toolkit to classify genomes with the Genome Taxonomy Database\", "
                        + "Bioinformatics 36(6):1925–1927." ) );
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
