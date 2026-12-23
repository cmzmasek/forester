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

import java.awt.*;
import java.awt.datatransfer.Clipboard;
import java.awt.datatransfer.ClipboardOwner;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.Files;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.net.URI;
import java.net.URL;
import java.security.KeyManagementException;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.EnumSet;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.SortedSet;
import java.util.TreeSet;

import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import javax.imageio.ImageTypeSpecifier;
import javax.imageio.ImageWriteParam;
import javax.imageio.ImageWriter;
import javax.imageio.metadata.IIOMetadata;
import javax.imageio.metadata.IIOMetadataNode;
import javax.imageio.stream.ImageOutputStream;
import javax.swing.JOptionPane;

import org.forester.io.parsers.PhylogenyParser;
import org.forester.io.parsers.nexus.NexusPhylogeniesParser;
import org.forester.io.parsers.nhx.NHXParser;
import org.forester.io.parsers.nhx.NHXParser.TAXONOMY_EXTRACTION;
import org.forester.io.parsers.tol.TolParser;
import org.forester.io.parsers.util.ParserUtils;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyMethods;
import org.forester.phylogeny.PhylogenyMethods.DESCENDANT_SORT_PRIORITY;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.archaeopteryx.phylogeny.data.RenderableDomainArchitecture;
import org.forester.phylogeny.data.BranchWidth;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.DomainArchitecture;
import org.forester.phylogeny.data.ProteinDomain;
import org.forester.phylogeny.data.NodeData;
import org.forester.phylogeny.data.PhylogenyDataUtil;
import org.forester.phylogeny.data.Sequence;
import org.forester.phylogeny.data.Taxonomy;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import org.forester.util.ForesterUtil;
import org.forester.util.TaxonomyUtil;

public final class AptxUtil {

    public static enum GraphicsExportType {
        JPG("jpg"),
        PDF("pdf"),
        PNG("png"),
        TIFF("tif"),
        SVG("svg"),
        EPS("eps");

        private final String _suffix;

        private GraphicsExportType(final String suffix) {
            _suffix = suffix;
        }

        @Override
        public String toString() {
            return _suffix;
        }
    }

    // Built lazily (NOT at class-load) and refreshable, so fonts registered at startup (see FontResources)
    // are reflected no matter when this class is first touched -- the old static-final cache forced a brittle
    // "register the bundled fonts before AptxUtil is loaded" ordering.
    private static String[] _available_font_families_sorted;

    /**
     * Assigns each taxon a visually distinct color from a qualitative palette: hues spread evenly
     * around the wheel with a slight saturation/brightness alternation so adjacent entries separate
     * further. Deterministic in the input's (sorted) iteration order, so the same set of taxa always
     * yields the same colors and exports are reproducible.
     * Returns a map in the same order as the input.
     */
    /**
     * Tableau 10 -- the shared, curated qualitative palette for categorical annotation coloring (stacked-bar &amp;
     * pie series, protein domains, and -- via {@link PropertyColorScheme} -- color strips / symbols /
     * color-by-property); the taxonomic-rank marks have their own, {@link #RANK_PALETTE}. Muted and balanced, so
     * many categories read as distinct without clashing. {@link #qualitativeColor} extends it past ten.
     */
    final static Color[] TABLEAU_10 = { new Color( 0x4E79A7 ), new Color( 0xF28E2B ), new Color( 0xE15759 ),
            new Color( 0x76B7B2 ), new Color( 0x59A14F ), new Color( 0xEDC948 ), new Color( 0xB07AA1 ),
            new Color( 0xFF9DA7 ), new Color( 0x9C755F ), new Color( 0xBAB0AC ) };

    /**
     * The taxonomic-rank marks' OWN palette -- clade boxes, bars and Colorize Subtrees by rank -- so the rank legend
     * and the Color-by legend beside it never hand out the same colours (Christian, 2026-11-01: "own colors"; both
     * had dealt Tableau 10 from its start, and a genus and a host came out the same blue). Picked from published
     * qualitative palettes (d3 category10's purple, Carto Bold's teal, ColorBrewer Dark2's magenta, Paul Tol's
     * olive, Carto Antique's taupe, ...) and ordered so the FIRST colours are the farthest from the first colours of
     * both Color-by palettes (Tableau 10, Okabe-Ito): each of the first five is at least 16 CIEDE2000 units from
     * each of their first five (Tableau against itself: 0). Every colour is mid-light (CIELAB L 48.7-67.1), so a thin
     * branch, a bar and an 18% box wash read on the white canvas and on the dark one (#2B2B2B) alike; Paul Tol's
     * muted set, the other candidate, has an indigo (L 22) that vanishes there.
     */
    final static Color[] RANK_PALETTE = { new Color( 0x9467BD ), new Color( 0x008695 ), new Color( 0xE7298A ),
            new Color( 0x999933 ), new Color( 0x8C785D ), new Color( 0xEE8866 ), new Color( 0x8DA0CB ),
            new Color( 0x68855C ), new Color( 0xA06177 ), new Color( 0xA6761D ) };

    /**
     * A qualitative color for index {@code i} from {@code base}. Within the palette it is {@code base[i]};
     * BEYOND it, the palette is extended by lightening (odd extra cycles) / darkening (even) toward white /
     * black rather than plainly repeating, so a large number of categories stays distinguishable and on-palette.
     */
    final static Color qualitativeColor( final Color[] base, final int i ) {
        final int len = base.length;
        final Color c = base[ i % len ];
        final int cycle = i / len;
        if ( cycle == 0 ) {
            return c;
        }
        final double f = Math.min( 0.55, 0.2 * cycle );
        return ( ( cycle % 2 ) == 1 ) ? TreePanelUtil.blend( c, Color.WHITE, f )
                                      : TreePanelUtil.blend( c, Color.BLACK, f );
    }

    /** Whether {@code s} is a number under the JOINT visualization grammar ({@code PropertyColorScheme.isVisNumber}):
     *  an optional sign, digits with an optional fraction, an optional exponent -- not Java's parseDouble (which takes
     *  "Infinity" and "NaN"). Public for the annotation importer, which lives in another package. */
    public static boolean isNumberByVisGrammar(final String s) {
        return PropertyColorScheme.isVisNumber((s == null) ? null : s.trim());
    }

    /** The qualitative palette colour at index {@code i} ({@link #qualitativeColor} over Tableau 10) -- public for the
     *  domain renderer, which lives in another package. */
    public static Color paletteColor(final int i) {
        return qualitativeColor(TABLEAU_10, i);
    }

    /** {@link #assignDistinctColors} over the rank marks' own {@link #RANK_PALETTE}: each taxon in the input's (sorted)
     *  order takes the next colour, extended past ten as {@link #qualitativeColor} does. */
    final static Map<String, Color> assignRankColors(final SortedSet<String> taxa) {
        return dealColors(taxa, RANK_PALETTE);
    }

    final static Map<String, Color> assignDistinctColors(final SortedSet<String> taxa) {
        return dealColors(taxa, TABLEAU_10);
    }

    /** {@code palette} dealt to {@code taxa} in their order, extended past its end ({@link #qualitativeColor}). */
    private static Map<String, Color> dealColors(final SortedSet<String> taxa, final Color[] palette) {
        final Map<String, Color> result = new LinkedHashMap<String, Color>();
        if (taxa == null) {
            return result;
        }
        int i = 0;
        for (final String taxon : taxa) {
            result.put(taxon, qualitativeColor(palette, i++));
        }
        return result;
    }

    /**
     * {@code n} visually distinct colours in INDEX order -- the same curated qualitative palette (Tableau 10)
     * {@link #assignDistinctColors} paints taxa with, but for series that have a natural ORDER rather than names
     * (e.g. the coloured segments of a stacked-bar annotation column). Deterministic, so exports are reproducible.
     */
    final static java.util.List<Color> distinctColors( final int n ) {
        final java.util.List<Color> result = new java.util.ArrayList<Color>();
        for( int i = 0; i < n; ++i ) {
            result.add( qualitativeColor( TABLEAU_10, i ) );
        }
        return result;
    }


    final static public boolean isHasAtLeastNodeWithEvent(final Phylogeny phy) {
        final PhylogenyNodeIterator it = phy.iteratorPostorder();
        while (it.hasNext()) {
            if (it.next().getNodeData().isHasEvent()) {
                return true;
            }
        }
        return false;
    }

    /**
     * Returns true if at least one branch has a length larger than zero.
     *
     * @param phy
     */
    final static public boolean isHasAtLeastOneBranchLengthLargerThanZero(final Phylogeny phy) {
        final PhylogenyNodeIterator it = phy.iteratorPostorder();
        while (it.hasNext()) {
            if (it.next().getDistanceToParent() > 0.0) {
                return true;
            }
        }
        return false;
    }

    /**
     * Is this tree measured enough to open as a PHYLOGRAM rather than a cladogram? Judged over the INTERNAL,
     * NON-ROOT branches only.
     * <p>
     * Two decisions, both learned from a real file (a 39 MB BV-BRC influenza tree, 18512 nodes, that opened as a
     * cladogram in both Archaeopteryx and Archaeopteryx.js):
     * <ul>
     * <li><b>The denominator is internal non-root branches, not every branch.</b> That tree has 13246 tips of
     * which only 2153 carry a length, but ALL 5265 internal non-root branches do. Counting every branch
     * uniformly gave 7418/18512 = 0.40 and called a completely measured topology a cladogram: 11093 absent TIP
     * lengths outvoted it. Tips left unmeasured are ordinary -- identical sequences collapsed into polytomies
     * write no tip length -- while the internal branches are what a phylogram actually positions. The ROOT is
     * excluded because a branch length is a property of the branch ABOVE a node and the root has none (the same
     * rule that keeps the root out of the confidence promotion); without that exclusion a star tree reads 0/0.
     * <li><b>"Has a length" is the test, not "is positive".</b> A zero-length branch is a measurement, not a
     * missing one -- it is how a polytomy is written -- so an explicit 0.0 counts as measured. Absence is
     * distinguishable here because it has its own sentinel ({@link PhylogenyDataUtil#BRANCH_LENGTH_DEFAULT}).
     * </ul>
     * A tree with no internal branches at all (a star) has nothing to judge, so it falls back to its tips.
     * <p>
     * The threshold is a STRICT majority: at exactly half, half the scale-bearing branches are unmeasured, and
     * drawing that to scale puts those nodes at zero distance and misrepresents the topology -- a cladogram is
     * the honest answer there. (Matched with Archaeopteryx.js, which uses the same strict test.)
     * <p>
     * This does NOT decide whether a phylogram is possible -- {@link #isHasAtLeastOneBranchLengthLargerThanZero}
     * gates that first, so a tree whose every length is zero cannot become a degenerate zero-depth phylogram.
     */
    final static public boolean isMostlyMeasuredForPhylogram(final Phylogeny phy) {
        int internal_measured = 0;
        int internal_total = 0;
        int tips_measured = 0;
        int tips_total = 0;
        for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            final boolean measured = n.getDistanceToParent() != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT;
            if (n.isExternal()) {
                ++tips_total;
                if (measured) {
                    ++tips_measured;
                }
            }
            else if (!n.isRoot()) {
                ++internal_total;
                if (measured) {
                    ++internal_measured;
                }
            }
        }
        if (internal_total > 0) {
            return ((((double) internal_measured) / internal_total) > 0.5);
        }
        return (tips_total > 0) && ((((double) tips_measured) / tips_total) > 0.5);
    }

    final static public boolean isHasNoBranchLengthSmallerThanZero(final Phylogeny phy) {
        final PhylogenyNodeIterator it = phy.iteratorPostorder();
        while (it.hasNext()) {
            final PhylogenyNode n = it.next();
            if (n.getDistanceToParent() < 0.0 && !n.isRoot()) {
                return false;
            }
        }
        return true;
    }

    final static public boolean isHasAtLeastOneBranchWithSupportValues(final Phylogeny phy) {
        final PhylogenyNodeIterator it = phy.iteratorPostorder();
        while (it.hasNext()) {
            if (it.next().getBranchData().isHasConfidences()) {
                return true;
            }
        }
        return false;
    }

    final static public boolean isHasAtLeastOneNodeWithDomainArchitecture(final Phylogeny phy) {
        final PhylogenyNodeIterator it = phy.iteratorPostorder();
        while (it.hasNext()) {
            final PhylogenyNode n = it.next();
            if (n.getNodeData().isHasSequence()
                    && (n.getNodeData().getSequence().getDomainArchitecture() != null)) {
                return true;
            }
        }
        return false;
    }

    /** Whether at least one EXTERNAL tip carries an ALIGNED, non-empty molecular sequence -- i.e. the tree holds an
     *  alignment to show beside it (from a loaded FASTA written onto the tips, or embedded phyloXML {@code <mol_seq>}). */
    final static public boolean hasAlignedSequences(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty()) {
            return false;
        }
        for (final PhylogenyNode ext : phy.getExternalNodes()) {
            if (ext.getNodeData().isHasSequence()) {
                final org.forester.phylogeny.data.Sequence seq = ext.getNodeData().getSequence();
                if (seq.isMolecularSequenceAligned() && !ForesterUtil.isEmpty(seq.getMolecularSequence())) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Assign an aesthetically distinct colour to every protein-domain NAME present in {@code phy} -- the palette the
     * flat domain renderer uses. Colours are spread over the sorted set of names (the same helper the rank colouriser
     * uses), so similar names never collide. Display-only, recomputed on each load; a domain name first seen after
     * this takes the NEXT unused palette colour on demand ({@code RenderableDomainArchitecture.colorFor}). No domain
     * colour is ever computed from the characters of its name.
     */
    static void assignDomainPalette(final Phylogeny loading_phy, final MainPanel main_panel) {
        // Assign scattered colours over the DRAWN domains of every open tree (plus the just-loaded one), so a domain
        // shared across tabs gets ONE consistent colour and every tab's boxes come from the palette (not the hash
        // fallback). Only the domains a user actually SEES (passing each tree's E-value cutoff) share the palette --
        // NOT the whole domain vocabulary a big phyloXML may carry (hundreds of names would crush the drawn few into
        // one hue band). Re-run on LOAD and whenever the E-value threshold changes (which changes the drawn set).
        final SortedSet<String> names = new TreeSet<String>();
        if (loading_phy != null) {
            // a just-loaded tree's panel is still at the default threshold
            gatherDomainNames(loading_phy, AptxConstants.DOMAIN_STRUCTURE_E_VALUE_THR_DEFAULT_EXP, names);
        }
        if (main_panel != null) {
            for (final TreePanel tp : main_panel.getTreePanels()) {
                gatherDomainNames(tp.getPhylogeny(), tp.getDomainStructureEvalueThresholdExp(), names);
            }
        }
        if (!names.isEmpty()) {
            RenderableDomainArchitecture.setColorMap(assignDistinctColors(names));
        }
    }

    // package-private (not private) so AptxUtilTest can verify the E-value filtering + null-name skip directly.
    static void gatherDomainNames(final Phylogeny phy, final int e_value_thr_exp, final SortedSet<String> names) {
        if ((phy == null) || phy.isEmpty()) {
            return;
        }
        // Only DRAWN domains (passing the E-value cutoff) get a palette colour; the renderer uses the same condition.
        final double thr = Math.pow(10, e_value_thr_exp);
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext();) {
            final PhylogenyNode n = it.next();
            if (n.getNodeData().isHasSequence() && (n.getNodeData().getSequence().getDomainArchitecture() != null)) {
                final DomainArchitecture da = n.getNodeData().getSequence().getDomainArchitecture();
                for (final ProteinDomain d : da.getDomains().values()) {
                    if ((d.getName() != null) && (d.getConfidence() <= thr)) {
                        names.add(d.getName());
                    }
                }
            }
        }
    }

    /** True when at least one INTERNAL node carries a node-age {@code <date>} whose bounds have a real width
     *  ({@link #hasDateIntervalWidth}) -- i.e. an HPD interval to draw as a Node Age Bar (as produced by
     *  BEAST/TreeAnnotator height_95%_HPD, or a dated phyloXML). */
    final static public boolean isHasAtLeastOneInternalNodeWithDateInterval(final Phylogeny phy) {
        for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (!n.isExternal() && hasDateIntervalWidth(n.getNodeData().getDate())) {
                return true;
            }
        }
        return false;
    }

    /**
     * How far apart an interval's bounds must lie, as a fraction of their own magnitude, to be a WIDTH rather than
     * arithmetic noise. TreeAnnotator computes a tip's height as a subtraction, so an EXACTLY dated tip comes out as
     * {@code height_95%_HPD={9.0,9.000000000000004}} -- a "range" 0.00000000000001 years wide. Taken literally (as
     * both implementations did until 2026-09-17) that switched the fossil-range overlay on for a virus tree and drew
     * a 1 px bracketed range under every one of influenza.tree's 686 tips. Double noise is a few parts in 1e16, a
     * real interval is never a billionth of its own age, so 1e-9 separates them by seven orders of magnitude at
     * either end. Relative, because the same predicate serves calendar years (~2000) and geologic ages (~0 to 4500).
     */
    private final static double DATE_INTERVAL_WIDTH_FRACTION = 1e-9;

    /**
     * Whether a date states an interval with a real WIDTH -- both bounds present and further apart than
     * {@link #DATE_INTERVAL_WIDTH_FRACTION} of their magnitude. An uncertainty or a range is one; Auspice's {d,d} for
     * an exactly dated sample is not, and neither is TreeAnnotator's float noise.
     * <p>
     * THE one width test: every overlay that draws an interval asks it -- the fossil-range bars and the node-age (HPD)
     * bars, rectangular and circular, and the load-time auto-enable of both -- so a bound pair that draws nothing can
     * never switch a toggle on, and vice versa.
     */
    final static boolean hasDateIntervalWidth(final org.forester.phylogeny.data.Date d) {
        if ((d == null) || (d.getMin() == null) || (d.getMax() == null)) {
            return false;
        }
        final double min = d.getMin().doubleValue();
        final double max = d.getMax().doubleValue();
        // abs: a reversed pair states a width too, and every painter is already robust to swapped bounds
        final double scale = Math.max(1.0, Math.max(Math.abs(min), Math.abs(max)));
        return Math.abs(max - min) > (DATE_INTERVAL_WIDTH_FRACTION * scale);
    }

    /** A date with a minimum and a maximum that differ by a real width, i.e. an uncertainty or a range -- see
     *  {@link #hasDateIntervalWidth}. */
    final static boolean isGenuineDateInterval(final PhylogenyNode n) {
        return hasDateIntervalWidth(n.getNodeData().getDate());
    }

    /** True when the tree has FOSSIL RANGES to draw: tips with a date interval, on a tree that is NOT on calendar
     *  time. On calendar time (a Nextstrain / TreeTime tree) a tip interval is a sampling-date uncertainty -- see
     *  {@link #isHasSampledTipWithDateUncertainty} -- and auto-enabling a geologic overlay for it is what both
     *  Nextstrain readers used to avoid by throwing those intervals away. */
    final static boolean isHasFossilRanges(final Phylogeny phy) {
        // the dates' MEANING (their unit), not the axis: a divergence tree whose tips carry sampling dates in years
        // draws no axis, and its tip intervals are still sampling-date uncertainty, never fossil ranges
        if (dateUnitAxisType(phy) == Options.TIME_AXIS_TYPE.CALENDAR) {
            return false;
        }
        // a RANGE has a width: TreeAnnotator writes height_95%_HPD={0.0,0.0} on a tip it did not sample, which is no
        // first-to-last appearance and must not switch the fossil overlay on
        for (final PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
            if (isGenuineDateInterval(it.next())) {
                return true;
            }
        }
        return false;
    }

    /** True when a tree on CALENDAR time has at least one tip whose sampling date is uncertain (a date interval with
     *  a width): the Node Age Bars draw it. */
    final static boolean isHasSampledTipWithDateUncertainty(final Phylogeny phy) {
        if (dateUnitAxisType(phy) != Options.TIME_AXIS_TYPE.CALENDAR) {
            return false;
        }
        for (final PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
            if (isGenuineDateInterval(it.next())) {
                return true;
            }
        }
        return false;
    }

    /** True when at least one EXTERNAL node (tip) carries a node-age {@code <date>} whose bounds have a real width
     *  ({@link #hasDateIntervalWidth}) -- i.e. a fossil stratigraphic range (First/Last Appearance Datum) to draw as a
     *  Fossil Range Bar. The tip analogue
     *  of {@link #isHasAtLeastOneInternalNodeWithDateInterval}. WHAT the interval means is the tree's to say:
     *  {@link #isHasFossilRanges} / {@link #isHasSampledTipWithDateUncertainty}. */
    final static public boolean isHasAtLeastOneExternalNodeWithDateInterval(final Phylogeny phy) {
        for (final PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
            if (hasDateIntervalWidth(it.next().getNodeData().getDate())) {
                return true;
            }
        }
        return false;
    }

    // The number of distinct {@link DisplayOption}s scanForDataPresence can report (kept in sync by
    // hand with the present.add(...) calls below); used to short-circuit the scan once every flag has
    // been found.
    private final static int NUM_DATA_PRESENCE_FLAGS = 20;

    /**
     * Scans the whole tree once and returns the set of {@link DisplayOption}s for which at least one
     * node actually carries the corresponding data.
     * The control panel uses this to show only the checkboxes that would do something for the
     * current tree, instead of an intimidating wall of toggles that silently do nothing. A single
     * pre-order pass; each flag is tested only until it is found, and the whole scan stops early
     * once every flag is set (cheap even on very large trees).
     */
    public final static Set<DisplayOption> scanForDataPresence(final Phylogeny phy) {
        final Set<DisplayOption> present = EnumSet.noneOf(DisplayOption.class);
        if ((phy == null) || phy.isEmpty()) {
            return present;
        }
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext();) {
            final PhylogenyNode n = it.next();
            final NodeData nd = n.getNodeData();
            if (!present.contains(DisplayOption.SHOW_NODE_NAMES) && !ForesterUtil.isEmpty(n.getName())) {
                present.add(DisplayOption.SHOW_NODE_NAMES);
            }
            // Offer "Shorten Labels" exactly when shortening could DO something -- i.e. gated on the same
            // threshold the shortening itself uses. The option defaults ON, so a higher gate here would let it
            // shorten names while its checkbox stayed hidden and the user had no way to switch it off.
            if (!present.contains(DisplayOption.SHORTEN_LABELS) && n.isExternal() && (n.getName() != null)
                    && (n.getName().length() > SHORTEN_NAME_MAX_LENGTH)) {
                present.add(DisplayOption.SHORTEN_LABELS);
            }
            // Match the renderer: it writes the branch length whenever it is set to anything other than
            // the "no length" sentinel (so legitimate zero-length and negative branches count too).
            if (!present.contains(DisplayOption.WRITE_BRANCH_LENGTH_VALUES)
                    && (n.getDistanceToParent() != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT)) {
                present.add(DisplayOption.WRITE_BRANCH_LENGTH_VALUES);
            }
            if (!present.contains(DisplayOption.SHOW_BRANCH_EVENTS) && nd.isHasProperties()
                    && !BranchEventText.eventsOf(n).isEmpty()) {
                present.add(DisplayOption.SHOW_BRANCH_EVENTS);
            }
            if (!present.contains(DisplayOption.WRITE_CONFIDENCE_VALUES) && n.getBranchData().isHasConfidences()) {
                present.add(DisplayOption.WRITE_CONFIDENCE_VALUES);
            }
            if (!present.contains(DisplayOption.WIDTH_BRANCHES) && (n.getBranchData().getBranchWidth() != null)
                    && (n.getBranchData().getBranchWidth().getValue() != BranchWidth.BRANCH_WIDTH_DEFAULT_VALUE)) {
                present.add(DisplayOption.WIDTH_BRANCHES);
            }
            if (!present.contains(DisplayOption.USE_STYLE)
                    && (((nd.getNodeVisualData() != null) && !nd.getNodeVisualData().isEmpty())
                            || (n.getBranchData().getBranchColor() != null))) {
                present.add(DisplayOption.USE_STYLE);
            }
            if (!present.contains(DisplayOption.WRITE_EVENTS) && nd.isHasEvent()) {
                present.add(DisplayOption.WRITE_EVENTS);
            }
            if (!present.contains(DisplayOption.SHOW_PROPERTIES) && (nd.getProperties() != null)
                    && (nd.getProperties().size() > 0)) {
                present.add(DisplayOption.SHOW_PROPERTIES);
            }
            if (nd.isHasTaxonomy()) {
                final Taxonomy t = nd.getTaxonomy();
                if (!present.contains(DisplayOption.SHOW_TAX_CODE) && !ForesterUtil.isEmpty(t.getTaxonomyCode())) {
                    present.add(DisplayOption.SHOW_TAX_CODE);
                }
                if (!present.contains(DisplayOption.SHOW_TAXONOMY_SCIENTIFIC_NAMES)
                        && !ForesterUtil.isEmpty(t.getScientificName())) {
                    present.add(DisplayOption.SHOW_TAXONOMY_SCIENTIFIC_NAMES);
                }
                if (!present.contains(DisplayOption.SHOW_TAXONOMY_COMMON_NAMES)
                        && !ForesterUtil.isEmpty(t.getCommonName())) {
                    present.add(DisplayOption.SHOW_TAXONOMY_COMMON_NAMES);
                }
                if (!present.contains(DisplayOption.SHOW_TAX_RANK) && !ForesterUtil.isEmpty(t.getRank())) {
                    present.add(DisplayOption.SHOW_TAX_RANK);
                }
            }
            if (nd.isHasSequence()) {
                final Sequence s = nd.getSequence();
                if (!present.contains(DisplayOption.SHOW_SEQ_NAMES) && !ForesterUtil.isEmpty(s.getName())) {
                    present.add(DisplayOption.SHOW_SEQ_NAMES);
                }
                if (!present.contains(DisplayOption.SHOW_GENE_NAMES) && !ForesterUtil.isEmpty(s.getGeneName())) {
                    present.add(DisplayOption.SHOW_GENE_NAMES);
                }
                if (!present.contains(DisplayOption.SHOW_SEQ_SYMBOLS) && !ForesterUtil.isEmpty(s.getSymbol())) {
                    present.add(DisplayOption.SHOW_SEQ_SYMBOLS);
                }
                // Match the renderer: it draws the accession (source and/or value) whenever one exists.
                if (!present.contains(DisplayOption.SHOW_SEQUENCE_ACC) && (s.getAccession() != null)) {
                    present.add(DisplayOption.SHOW_SEQUENCE_ACC);
                }
                if (!present.contains(DisplayOption.SHOW_DOMAIN_ARCHITECTURES)
                        && (s.getDomainArchitecture() != null)) {
                    present.add(DisplayOption.SHOW_DOMAIN_ARCHITECTURES);
                }
                // Match the renderer: the alignment is built from the EXTERNAL nodes' aligned sequences
                // (TreePanel.alignmentLength), so an aligned sequence hanging off an internal node draws nothing
                // and must not offer the checkbox. An empty string is no alignment either.
                // a tree of GENOMES: some tip carries a region of two genes or more (GeneRegions.hasGenomeRegions)
                if (!present.contains(DisplayOption.SHOW_GENES) && n.isExternal() && (nd.getSequences().size() > 1)) {
                    final GeneRegions.Region region = GeneRegions.geneRegionOf(n);
                    if ((region != null) && (region.genes.size() >= 2)) {
                        present.add(DisplayOption.SHOW_GENES);
                    }
                }
                if (!present.contains(DisplayOption.SHOW_MSA) && n.isExternal() && s.isMolecularSequenceAligned()
                        && !ForesterUtil.isEmpty(s.getMolecularSequence())) {
                    present.add(DisplayOption.SHOW_MSA);
                }
            }
            if (present.size() >= NUM_DATA_PRESENCE_FLAGS) {
                break;
            }
        }
        return present;
    }

    /** Longer than this and a displayed name is shortened. Archaeopteryx.js SHORTEN_NAME_MAX_LENGTH. */
    public final static int SHORTEN_NAME_MAX_LENGTH = 8 + 8 + 2;

    /** Characters kept at each END of a shortened name. Archaeopteryx.js shortenName(name, 8). */
    public final static int SHORTEN_NAME_KEEP = 8;

    /** The separators a shared prefix is cut back to, and stripped from the front of what remains. */
    private final static String NAME_SEPARATORS = " /|_.-:";

    /** The shortest shared prefix worth stripping -- below this it is not the boring part of a name. */
    private final static int MIN_COMMON_PREFIX_LENGTH = 6;

    /**
     * A shared prefix must be carried by at least this fraction of the tips.
     * <p>
     * The old rule was effectively 1.0 -- the longest common prefix of EVERY tip -- which a handful of oddly-named
     * tips could veto for the whole tree. Measured on a 13,246-tip BV-BRC influenza tree: 13,096 tips share a
     * 53-character preamble and 150 do not, so the prefix came back EMPTY and every label rendered as 8 characters
     * of pure boilerplate ("Alphainf..213/2024").
     * <p>
     * 0.95 is deliberately CONSERVATIVE, and the measurement is why. Over the real-tree corpus every value from
     * 0.50 to 0.95 returns the IDENTICAL prefix on every tree, so the data gives no reason to go lower -- while a
     * lower value starts accepting SPLIT trees, where stripping is wrong: on a 50/50 "HumanSample_" /
     * "MouseSample_" tree, 0.50 strips one group and leaves the other, so the two halves stop being comparable.
     * This value refuses that and every 90/10 split, and still clears the influenza case (98.9%) with margin.
     * <p>
     * CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js -- agreed jointly; change both or neither.
     */
    private final static double MIN_PREFIX_TIP_FRACTION = 0.95;

    /**
     * The boring part of the tip names: the longest prefix carried by at least
     * {@value #MIN_PREFIX_TIP_FRACTION} of the external node names, cut back to the last separator so no word is
     * split, and only when it is at least {@value #MIN_COMMON_PREFIX_LENGTH} characters. Empty when there is
     * nothing worth stripping.
     * <p>
     * CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js (`forester.commonNamePrefix`) -- this is a port, and the
     * two must not drift. The comparison is CASE-INSENSITIVE ("Influenza A virus" and "Influenza A Virus" are the
     * same boring prefix), so callers must strip by LENGTH after an ignore-case test, never by exact match.
     * <p>
     * Why it exists: when every tip starts with "Influenza A virus ...", a shortener that keeps the first
     * characters keeps exactly the characters that carry no information.
     * <p>
     * Why a FRACTION and not all tips: see {@link #MIN_PREFIX_TIP_FRACTION}. The tips that do NOT carry the prefix
     * need no special handling -- {@link #shortenLabel} tests that a label actually starts with the prefix before
     * stripping it, so a minority tip simply keeps its full name.
     * <p>
     * One deliberate simplification against the JS original: JS reads the label PROPERTY value when a label ref is
     * in effect and falls back to the node name; the desktop shortens {@code node.getName()} specifically (label
     * properties are appended separately), so this reads names only -- the JS fallback path, which is the common case.
     */
    public final static String commonNamePrefix(final Phylogeny phy) {
        return commonNamePrefix(phy, MIN_PREFIX_TIP_FRACTION);
    }

    /**
     * {@link #commonNamePrefix(Phylogeny)} with an explicit fraction, so a test can pin the boundary behaviour and
     * so {@code min_fraction == 1.0} still reproduces the original all-tips rule exactly.
     */
    static String commonNamePrefix(final Phylogeny phy, final double min_fraction) {
        if ((phy == null) || phy.isEmpty()) {
            return "";
        }
        return commonNamePrefix(tipNames(phy.iteratorPreorder()), min_fraction);
    }

    /** The same prefix over the tips of ONE clade -- a collapsed clade's name when nothing better names it
     *  (Archaeopteryx.js {@code collapsedName} calls {@code forester.commonNamePrefix} on the clade's node). */
    static String commonNamePrefix(final PhylogenyNode clade) {
        return (clade == null) ? ""
                : commonNamePrefix(tipNames(new org.forester.phylogeny.iterators.PreorderTreeIterator(clade)),
                        MIN_PREFIX_TIP_FRACTION);
    }

    /** The trimmed, non-empty external node names in iteration order. */
    private static List<String> tipNames(final PhylogenyNodeIterator it) {
        final List<String> names = new ArrayList<>();
        while (it.hasNext()) {
            final PhylogenyNode n = it.next();
            if (!n.isExternal() || (n.getName() == null)) {
                continue;
            }
            final String name = n.getName().trim();
            if (!name.isEmpty()) {
                names.add(name);
            }
        }
        return names;
    }

    private static String commonNamePrefix(final List<String> names, final double min_fraction) {
        if (names.size() < 2) {
            return "";
        }
        // Archaeopteryx.js's preOrderTraversalAll walks children in REVERSE, so its first name is the LAST tip.
        // The prefix LENGTH is order-independent, and the only consumer strips by length with an ignore-case
        // test -- so this affects nothing a user can see. We match it anyway so the two implementations return
        // the identical STRING and a cross-check never reports a phantom difference.
        Collections.reverse(names);
        final String lower_prefix = sharedPrefixLowerCase(names, min_fraction);
        if (lower_prefix.isEmpty()) {
            return "";
        }
        // Casing comes from the first name -- in the SAME traversal order the two implementations share -- that
        // actually carries the prefix, so both sides return the identical string.
        String prefix = null;
        final List<String> carriers = new ArrayList<>();
        for (final String name : names) {
            if (startsWithIgnoreCase(name, lower_prefix)) {
                if (prefix == null) {
                    prefix = name.substring(0, lower_prefix.length());
                }
                carriers.add(name);
            }
        }
        if (prefix == null) {
            return "";
        }
        // Trim back to the last separator ONLY when the prefix actually splits a word -- "ABC_ho" against
        // "ABC_house"/"ABC_horse" does; "Influenza A virus" against "...virus A/x" and "...virus(A/y)" does not.
        // Only the names that CARRY the prefix can say whether it splits a word; a name that does not share it at
        // all says nothing about where its words end.
        boolean splits_word = isAsciiAlnum(prefix.charAt(prefix.length() - 1));
        if (splits_word) {
            boolean any = false;
            for (final String name : carriers) {
                if ((name.length() > prefix.length()) && isAsciiAlnum(name.charAt(prefix.length()))) {
                    any = true;
                    break;
                }
            }
            splits_word = any;
        }
        if (splits_word) {
            int cut = -1;
            for (int i = prefix.length() - 1; i >= 0; --i) {
                if (NAME_SEPARATORS.indexOf(prefix.charAt(i)) >= 0) {
                    cut = i;
                    break;
                }
            }
            // Shortening only ever ADDS carriers, so the fraction still holds and needs no re-check.
            prefix = (cut >= 0) ? prefix.substring(0, cut + 1) : "";
        }
        return (prefix.length() >= MIN_COMMON_PREFIX_LENGTH) ? prefix : "";
    }

    /**
     * The longest lower-cased prefix carried by at least {@code min_fraction} of {@code names}, or "" if there is
     * none. Any k names sharing a prefix are CONTIGUOUS once sorted, so the answer is the best
     * {@code lcp(sorted[i], sorted[i + k - 1])} -- exact, and O(n log n) rather than the quadratic scan the
     * definition suggests. At {@code min_fraction == 1.0} this is k == n, i.e. the plain all-tips common prefix.
     */
    private static String sharedPrefixLowerCase(final List<String> names, final double min_fraction) {
        final int n = names.size();
        // Java and JavaScript both round IEEE 754 doubles, so Math.ceil agrees on both sides at every boundary.
        int k = (int) Math.ceil(min_fraction * n);
        if (k < 2) {
            k = 2;
        }
        if (k > n) {
            return "";
        }
        final String[] lower = new String[n];
        for (int i = 0; i < n; ++i) {
            lower[i] = names.get(i).toLowerCase(Locale.ROOT);
        }
        Arrays.sort(lower);
        int best_length = 0;
        int best_index = -1;
        for (int i = 0; (i + k - 1) < n; ++i) {
            final int l = commonPrefixLength(lower[i], lower[i + k - 1]);
            if (l > best_length) {
                best_length = l;
                best_index = i;
            }
        }
        return (best_length > 0) ? lower[best_index].substring(0, best_length) : "";
    }

    private static int commonPrefixLength(final String a, final String b) {
        final int max = Math.min(a.length(), b.length());
        int i = 0;
        while ((i < max) && (a.charAt(i) == b.charAt(i))) {
            ++i;
        }
        return i;
    }

    private static boolean startsWithIgnoreCase(final String s, final String lower_prefix) {
        return (s.length() >= lower_prefix.length())
                && s.substring(0, lower_prefix.length()).toLowerCase(Locale.ROOT).equals(lower_prefix);
    }

    private static boolean isAsciiAlnum(final char c) {
        return ((c >= 'A') && (c <= 'Z')) || ((c >= 'a') && (c <= 'z')) || ((c >= '0') && (c <= '9'));
    }

    /**
     * A display-shortened {@code label}, by the SAME method as Archaeopteryx.js: the tree's boring shared prefix is
     * dropped first (external nodes only, case-insensitively, then any leading separator), and what remains is cut
     * to its first and last {@value #SHORTEN_NAME_KEEP} characters joined by ".." once it exceeds
     * {@value #SHORTEN_NAME_MAX_LENGTH}.
     * <p>
     * Keeping BOTH ends is the point: a strain name's head and tail are where it differs from its neighbours, and
     * a head-only cut on names sharing a long prefix returns identical labels for different tips.
     * <p>
     * CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js -- change both or neither. Display-only: callers must not
     * write the result back onto the node, so export / Find / accession parsing keep the full text.
     */
    public final static String shortenLabel(final String label, final String common_prefix,
                                            final boolean is_external) {
        if (label == null) {
            return null;
        }
        String name = label;
        if (is_external && (common_prefix != null) && !common_prefix.isEmpty()
                && (name.length() > common_prefix.length())
                && name.substring(0, common_prefix.length()).equalsIgnoreCase(common_prefix)) {
            name = name.substring(common_prefix.length());
            while (!name.isEmpty() && (NAME_SEPARATORS.indexOf(name.charAt(0)) >= 0)) {
                name = name.substring(1);
            }
        }
        if (name.length() > SHORTEN_NAME_MAX_LENGTH) {
            return name.substring(0, SHORTEN_NAME_KEEP) + ".."
                    + name.substring(name.length() - SHORTEN_NAME_KEEP);
        }
        return name;
    }

    /** How strongly a tree looks like a time tree (see {@link #detectTimeTree}). */
    public enum TIME_TREE_KIND {
        DATED,       // most INTERNAL nodes carry a <date> value (isTimeTree) -> definitive, auto-label
        ULTRAMETRIC, // not DATED, branch lengths + all tips equidistant from the root, and no two dated tips disagree
                     // (equidistant tips sampled in different years are no time tree) -> only suggestive, OFFER
        NONE
    }

    // tips within this fraction of the deepest tip's root-distance count as "equidistant" (ultrametric)
    private final static double ULTRAMETRIC_TOLERANCE_FRACTION = 0.01;

    /**
     * Detects whether a phylogeny is a <em>time tree</em>. {@link TIME_TREE_KIND#DATED} -- a time tree by
     * {@link #isTimeTree}: a strict majority, and at least two, of its INTERNAL nodes (the root included) carry a
     * {@code <date>} value (a chronogram, a BEAST MCC tree, a Nextstrain tree) -- is definitive and is auto-labeled.
     * Tip dates alone never make one (until 0.11.190 a majority of dated TIPS did): a divergence tree in substitutions
     * per site whose tips carry their sampling dates is not a time tree, and wore the "Time tree · year" badge over
     * lengths that are not years; a tree whose lengths ARE years and whose tip labels date it is dated on every node
     * at load ({@link BranchLengthDateConverter}, {@link HeightDateConverter}) and so is a time tree here.
     * {@link TIME_TREE_KIND#ULTRAMETRIC} -- not DATED, but branch lengths are present and every tip is (within
     * tolerance) the same distance from the root -- is only <em>suggestive</em> (a UPGMA distance tree is ultrametric
     * too), so it should be OFFERED to the user, not asserted; and never when two dated tips disagree, since tips at
     * one distance from the root sampled in different years cannot be a time tree (a UPGMA tree carrying sampling
     * dates). Pure/headless.
     */
    public final static TIME_TREE_KIND detectTimeTree(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty() || (phy.getNumberOfExternalNodes() < 2)) {
            return TIME_TREE_KIND.NONE;
        }
        // a STRICT majority of INTERNAL nodes dated (and at least two): a chronogram (all internal nodes dated) is
        // DATED, but a genetic-distance tree carrying one or two fossil-calibration ages is not auto-asserted
        if (isTimeTree(phy)) {
            return TIME_TREE_KIND.DATED;
        }
        if (isUltrametric(phy) && datedTipsAgree(phy)) {
            return TIME_TREE_KIND.ULTRAMETRIC;
        }
        return TIME_TREE_KIND.NONE;
    }

    /** True when the tips that carry a {@code <date>} value all carry the SAME one (or none does): equidistant tips
     *  can only be a time tree's if they were sampled at one time. Compared as numbers (BigDecimal's compareTo). */
    static boolean datedTipsAgree(final Phylogeny phy) {
        java.math.BigDecimal first = null;
        for (final PhylogenyNodeIterator it = phy.iteratorExternalForward(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (!n.getNodeData().isHasDate() || (n.getNodeData().getDate().getValue() == null)) {
                continue;
            }
            final java.math.BigDecimal v = n.getNodeData().getDate().getValue();
            if (first == null) {
                first = v;
            }
            else if (first.compareTo(v) != 0) {
                return false;
            }
        }
        return true;
    }

    /**
     * CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js ({@code forester.isTimeTree}, agreed 2026-09-14): a tree
     * whose branch lengths are times -- a strict majority, and at least two, of its INTERNAL nodes (the root included)
     * carry a {@code <date>} value (a chronogram, a BEAST MCC tree, a Nextstrain tree). Such a tree is never
     * re-rooted. Tip dates alone do not count: re-rooting a tip-dated divergence tree is a normal step (root-to-tip
     * regression). This is the internal-node half of {@link #detectTimeTree}. Pure.
     */
    public final static boolean isTimeTree(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty()) {
            return false;
        }
        int internal = 0;
        int dated = 0;
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (n.isInternal()) {
                internal++;
                if (n.getNodeData().isHasDate() && (n.getNodeData().getDate().getValue() != null)) {
                    dated++;
                }
            }
        }
        return (dated >= 2) && ((dated * 2) > internal);
    }

    /** True when the tree has branch lengths and every tip is (within {@link #ULTRAMETRIC_TOLERANCE_FRACTION} of the
     *  deepest) the same distance from the root -- the geometric signature of a time tree with contemporaneous tips
     *  (also true of UPGMA distance trees, hence only suggestive). */
    public final static boolean isUltrametric(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty() || (phy.getNumberOfExternalNodes() < 2)) {
            return false;
        }
        double min = Double.MAX_VALUE;
        double max = -1;
        for (final PhylogenyNode n : phy.getExternalNodes()) {
            final double d = n.calculateDistanceToRoot();
            if (d < min) {
                min = d;
            }
            if (d > max) {
                max = d;
            }
        }
        if (max <= 0) {
            return false; // no meaningful branch lengths
        }
        return (max - min) <= (max * ULTRAMETRIC_TOLERANCE_FRACTION);
    }

    /** The time unit declared on a dated node's {@code <date>} (e.g. "mya", "years"), or null when none is set. */
    public final static String timeTreeUnit(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty()) {
            return null;
        }
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (n.getNodeData().isHasDate() && !ForesterUtil.isEmpty(n.getNodeData().getDate().getUnit())) {
                return n.getNodeData().getDate().getUnit();
            }
        }
        return null;
    }

    private final static java.util.Set<String> GEOLOGIC_DATE_UNITS = new java.util.HashSet<>(java.util.Arrays.asList(
            "mya", "ma", "myr", "myrs", "my", "ga", "gya", "bya", "kya", "million years", "billion years"));
    private final static java.util.Set<String> CALENDAR_DATE_UNITS = new java.util.HashSet<>(java.util.Arrays.asList(
            "year", "years", "yr", "yrs", "cal", "ce", "ad", "calendar", "calendar year", "calendar years"));

    /** Auto-derive the per-tree Time-Axis type -- the baseline the Time Axis follows unless the user overrides: the
     *  kind of time the tree's {@code <date>} unit states ({@link #dateUnitAxisType}), but ONLY on a time tree
     *  ({@link #isTimeTree}: most internal nodes dated, the root included). A time axis maps distance from the root to
     *  time, so it needs branch lengths that ARE time, and tip dates alone are no evidence of that: a divergence tree
     *  in substitutions per site whose tips carry their sampling dates (127 of 130 vfam_trees family trees, a BV-BRC
     *  tree, our own root-to-tip demo) was drawn under a calendar ruler, years read off substitutions (Christian,
     *  2026-10-24: "all these trees open with a year scale by default"). Such a tree derives {@code NONE}; the user who
     *  knows its lengths are years picks Calendar per tree, and the most-recent tip still calibrates it. Pure. */
    public final static Options.TIME_AXIS_TYPE deriveTimeAxisType(final Phylogeny phy) {
        if (!isTimeTree(phy)) {
            return Options.TIME_AXIS_TYPE.NONE;
        }
        return dateUnitAxisType(phy);
    }

    /** What kind of time the tree's {@code <date>} unit states: {@code GEOLOGIC} for ages before present
     *  ("mya"/"Ma"/"Ga"/...), {@code CALENDAR} for calendar years ("year"/"yr"/"CE"/...), else {@code NONE} -- no unit,
     *  or one we do not recognise (never a guess from the size of the numbers). This is what the dates MEAN, read off
     *  the first stated unit, on any tree: it decides what a tip's date interval is (a fossil range or a sampling-date
     *  uncertainty), which way a node-age bar runs and the clock plot's calendar. Whether the tree's BRANCH LENGTHS are
     *  that time is {@link #isTimeTree}; the axis asks both ({@link #deriveTimeAxisType}). Pure. */
    public final static Options.TIME_AXIS_TYPE dateUnitAxisType(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty()) {
            return Options.TIME_AXIS_TYPE.NONE;
        }
        final String unit = timeTreeUnit(phy);
        if (!ForesterUtil.isEmpty(unit)) {
            final String u = unit.trim().toLowerCase(java.util.Locale.ROOT);
            if (GEOLOGIC_DATE_UNITS.contains(u)) {
                return Options.TIME_AXIS_TYPE.GEOLOGIC;
            }
            if (CALENDAR_DATE_UNITS.contains(u)) {
                return Options.TIME_AXIS_TYPE.CALENDAR;
            }
        }
        // No unit, or one we do not recognise: DO NOT GUESS. A time axis states what the numbers MEAN, so a wrong
        // guess is worse than none -- it prints a confident, wrong claim across the figure.
        //
        // There used to be a magnitude fallback here: a majority of values in [1500,2200] -> CALENDAR, else
        // max > 10 with min near 0 -> GEOLOGIC. The second rule is the trap. BEAST writes node ages as an
        // UNIT-LESS `height`, so a perfectly ordinary influenza tree spanning 11 years satisfies it, and three real
        // trees (HA_continuous_MCC, HA_discrete_MCC, influenza.tree -- 1,372 dated nodes) were being drawn with
        // Neogene/Quaternary bands and labelled in millions of years. Measured over every dated tree in both
        // projects' corpora: EVERY tree carrying a unit derives correctly from the unit alone, NO tree relied on the
        // [1500,2200] calendar rule, and the only trees the fallback affected were the three it got wrong.
        //
        // A tree whose dates carry no unit therefore gets the plain numeric distance axis, and the user can still
        // choose an axis per tree (the Time Axis control) when they know what the numbers are.
        // Those three trees DO open on the calendar axis now, from evidence rather than magnitude: at load,
        // HeightDateConverter turns unit-less BEAST heights into calendar dates when the tip labels' sampling dates
        // agree with the heights (Christian, 2026-09-17), so they arrive here with the unit "year".
        return Options.TIME_AXIS_TYPE.NONE;
    }

    /** The top of every support scale we recognise: 0-1 posteriors, 0-100 bootstrap, 0-1000 MrBayes-style. */
    static final double MAX_SUPPORT_VALUE = 1000.0;

    /**
     * CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js (agreed 2026-09-08 -- change BOTH sides or neither):
     * does this tree's internal labels look like support values rather than clade names? True when
     * <em>every</em> non-empty internal label (the ROOT excluded -- it has no branch above it, so a label there
     * is never support) parses as a number in [0, {@link #MAX_SUPPORT_VALUE}], there are at least
     * <em>threshold</em> of them, and they are not clade NUMBERING.
     * <p>
     * The threshold is 2, dropping to 1 when some internal node already carries a confidence: brackets are
     * consumed by the parser, so a file mixing {@code )[100]:} and {@code )95:} can leave a single bare label,
     * and a flat "&ge; 2" would promote the bracketed ones and leave that one a stray name.
     * <p>
     * All-or-nothing on purpose: one real clade name vetoes the whole tree, so a mixed tree keeps its names
     * (use ALWAYS for those). Newick-family formats only -- phyloXML and Auspice JSON encode confidence.
     */
    public final static boolean internalNamesLookLikeConfidenceValues(final Phylogeny phy) {
        if ((phy == null) || phy.isEmpty()) {
            return false;
        }
        final List<Double> values = new ArrayList<>();
        boolean corroborated = false;
        for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (n.isExternal() || n.isRoot()) {
                continue;
            }
            if (n.getBranchData().isHasConfidences()) {
                corroborated = true; // already-parsed support is evidence the bare labels are support too
                continue;
            }
            final String name = n.getName();
            if (ForesterUtil.isEmpty(name)) {
                continue;
            }
            final Double v = supportLikeValue(name);
            if (v == null) {
                return false;
            }
            values.add(v);
        }
        if (values.size() < (corroborated ? 1 : 2)) {
            return false;
        }
        return !isCladeNumbering(values);
    }

    /**
     * {@code true} when the values are a permutation of 1..n -- i.e. clade NUMBERING, not support. Load-bearing,
     * not a nicety: without it a tree whose internal nodes are numbered 1, 2, 3 is silently promoted to
     * "1%, 2%, 3% support", which is wrong in a way that looks plausible enough to survive review.
     */
    static boolean isCladeNumbering(final List<Double> values) {
        final int n = values.size();
        if (new HashSet<>(values).size() != n) {
            return false; // support values repeat; a numbering does not
        }
        double min = Double.MAX_VALUE;
        double max = -Double.MAX_VALUE;
        for (final double v : values) {
            if (v != Math.floor(v)) {
                return false; // fractional -> a posterior scale, never a numbering
            }
            min = Math.min(min, v);
            max = Math.max(max, v);
        }
        return (min == 1.0) && (max == n);
    }

    /**
     * The value of a support-like label, or {@code null} when it is not one: a finite number in
     * [0, {@link #MAX_SUPPORT_VALUE}], bare or wrapped in {@code [ ]} (the bracketed support form).
     */
    static Double supportLikeValue(final String s) {
        String t = s.trim();
        if ((t.length() >= 2) && (t.charAt(0) == '[') && (t.charAt(t.length() - 1) == ']')) {
            t = t.substring(1, t.length() - 1).trim();
        }
        try {
            final double d = Double.parseDouble(t);
            if (!Double.isFinite(d) || (d < 0.0) || (d > MAX_SUPPORT_VALUE)) {
                return null;
            }
            return Double.valueOf(d);
        }
        catch (final NumberFormatException e) {
            return null;
        }
    }

    /** A number in [0, {@link #MAX_SUPPORT_VALUE}], optionally bracketed. */
    static boolean isSupportLikeNumber(final String s) {
        return supportLikeValue(s) != null;
    }

    /**
     * THE one place internal Newick labels become confidences -- every load path must come through here, or the
     * same tree reads differently depending on how it was opened. That is not hypothetical: before this existed,
     * File&gt;Open, the command-line launch and {@code aptx_render} each did their own thing, and the renderer
     * did nothing at all, so a bootstrap tree drew support in the window and bare names in a headless figure.
     * <p>
     * CROSS-IMPLEMENTATION CONTRACT with Archaeopteryx.js (agreed 2026-09-08). Returns the number of labels
     * promoted.
     */
    /**
     * For headless entry points (e.g. {@code aptx_render}) that have no live Options: applies the user's SAVED
     * policy. Keeping this here rather than in the caller is the point -- a command-line tool should not have to
     * know how effective options are assembled in order to read a tree the same way the window does.
     */
    public final static int applyInternalLabelPolicy(final Phylogeny[] phys, final PhylogenyParser parser) {
        return applyInternalLabelPolicy(phys,
                                        parser,
                                        MainFrameApplication.optionsWithSavedPreferences()
                                                .getConfidenceFromInternalLabels());
    }

    public final static int applyInternalLabelPolicy(final Phylogeny[] phys,
                                                     final PhylogenyParser parser,
                                                     final Options.CONFIDENCE_FROM_INTERNAL_LABELS policy) {
        return applyInternalLabelPolicy(phys, isNewickOrNexusParser(parser), policy);
    }

    /**
     * As {@link #applyInternalLabelPolicy(Phylogeny[], PhylogenyParser, Options.CONFIDENCE_FROM_INTERNAL_LABELS)},
     * for the load paths that have already worked out whether the source was a Newick-family file.
     */
    public final static int applyInternalLabelPolicy(final Phylogeny[] phys,
                                                     final boolean newick_family,
                                                     final Options.CONFIDENCE_FROM_INTERNAL_LABELS policy) {
        if ((phys == null) || (policy == null) || !newick_family) {
            return 0;
        }
        int promoted = 0;
        for (final Phylogeny phy : phys) {
            if ((phy == null) || phy.isEmpty()) {
                continue;
            }
            // BEFORE the policy gate, and under every policy: the evidence for this repair is structural (a value
            // glued to a TreeTime node name), not the statistical guess the policy governs -- under NEVER the user
            // would otherwise just be left looking at a node called "NODE_00000161.00".
            promoted += repairTreeTimeInternalLabels(phy);
            if (policy == Options.CONFIDENCE_FROM_INTERNAL_LABELS.NEVER) {
                continue;
            }
            if ((policy == Options.CONFIDENCE_FROM_INTERNAL_LABELS.AUTO)
                    && !internalNamesLookLikeConfidenceValues(phy)) {
                continue;
            }
            stripBracketsFromInternalNames(phy);
            promoted += promoteNumericInternalLabels(phy);
        }
        return promoted;
    }

    /** TreeTime's node name, then Bio.Phylo's "%1.2f" of the branch's confidence -- glued together, no separator. */
    private final static java.util.regex.Pattern TREETIME_GLUED_LABEL = java.util.regex.Pattern
            .compile("^(NODE_\\d{7})([01]\\.\\d{2})$");

    /**
     * TreeTime's Newick output glues an internal node's NAME to its CONFIDENCE: {@code NODE_00000161.00} is the node
     * {@code NODE_0000016} with confidence {@code 1.00} (TreeTime names nodes {@code "NODE_" + format(n, '07d')} --
     * always exactly seven digits -- and Bio.Phylo writes name and {@code "%1.2f"} confidence with nothing between
     * them; a node without a confidence stays a clean {@code NODE_0000020}). Splits them: the name is restored, the
     * value becomes the branch's confidence (type unset, as for every label promotion). Returns the number repaired.
     * <p>
     * DELIBERATELY NARROW -- three independent gates, all required. Do not loosen this to {@code Inner1} /
     * {@code node5} / a variable digit count: those are real names that happen to end in digits.
     * (i) the anchored pattern: NODE_ + exactly 7 digits + [01].dd; (ii) internal, non-root nodes without a
     * confidence of their own; (iii) a corpus gate: at least TWO labels of the tree match, or nothing is touched
     * (the all-or-nothing discipline of the TAXLABELS-index rule).
     * <p>
     * Desktop only: the TreeTime CLI Archaeopteryx.js tests against writes no .nwk (a named difference).
     */
    static int repairTreeTimeInternalLabels(final Phylogeny phy) {
        final List<PhylogenyNode> glued = new ArrayList<PhylogenyNode>();
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (n.isExternal() || n.isRoot() || n.getBranchData().isHasConfidences()
                    || ForesterUtil.isEmpty(n.getName())) {
                continue;
            }
            if (TREETIME_GLUED_LABEL.matcher(n.getName().trim()).matches()) {
                glued.add(n);
            }
        }
        if (glued.size() < 2) {
            return 0;
        }
        for (final PhylogenyNode n : glued) {
            final java.util.regex.Matcher m = TREETIME_GLUED_LABEL.matcher(n.getName().trim());
            m.matches();
            n.getBranchData().addConfidence(new Confidence(Double.parseDouble(m.group(2)), ""));
            n.setName(m.group(1));
        }
        return glued.size();
    }

    /**
     * THE one place a Newick-family parser is given the user's reading options -- underscores, taxonomy extraction,
     * tolerance for bad branch lengths, and whether {@code [&...]} bracket annotations (BEAST / FigTree / MrBayes /
     * TreeTime / Auspice) are read. For the same reason {@link #applyInternalLabelPolicy} exists: before this, the
     * window set all four and every other entry point set some or none, so {@code aptx_render} drew a BEAST tree
     * with no posterior, no node ages and one flat colour where the window drew all of them. A no-op for every other
     * parser.
     */
    public final static void applyParserOptions(final PhylogenyParser parser, final Options options) {
        if ((parser == null) || (options == null)) {
            return;
        }
        if (parser instanceof NHXParser) {
            final NHXParser nhx = (NHXParser) parser;
            nhx.setReplaceUnderscores(options.isReplaceUnderscoresInNhParsing());
            nhx.setTaxonomyExtraction(options.getTaxonomyExtraction());
            nhx.setAllowErrorsInDistanceToParent(options.isAllowErrorsInDistanceToParent());
        } else if (parser instanceof NexusPhylogeniesParser) {
            final NexusPhylogeniesParser nex = (NexusPhylogeniesParser) parser;
            nex.setReplaceUnderscores(options.isReplaceUnderscoresInNhParsing());
            nex.setTaxonomyExtraction(options.getTaxonomyExtraction());
        }
        applyBracketAnnotationOption(parser, options);
    }

    /** For headless entry points (e.g. {@code aptx_render}) that have no live Options: the user's SAVED ones. */
    public final static void applyParserOptions(final PhylogenyParser parser) {
        applyParserOptions(parser, MainFrameApplication.optionsWithSavedPreferences());
    }

    private final static void applyBracketAnnotationOption(final PhylogenyParser parser, final Options options) {
        if (parser instanceof NHXParser) {
            ((NHXParser) parser).setParseBeastStyleExtendedTags(options.isParseBeastStyleExtendedNexusTags());
        } else if (parser instanceof NexusPhylogeniesParser) {
            ((NexusPhylogeniesParser) parser)
                    .setParseBeastStyleExtendedTags(options.isParseBeastStyleExtendedNexusTags());
        }
    }

    /** Only the Newick family needs the promotion: phyloXML and Auspice JSON carry real confidences. */
    static boolean isNewickOrNexusParser(final PhylogenyParser parser) {
        return (parser instanceof NHXParser) || (parser instanceof NexusPhylogeniesParser);
    }

    /**
     * Per node: a numeric internal label becomes a confidence (type deliberately UNSET -- a value range cannot
     * tell bootstrap from posterior from aLRT, and a wrong type printed beside a number in a published figure is
     * worse than none) and the label is CLEARED -- a move, not a copy, or the value would be drawn twice.
     * <p>
     * A non-numeric label is left alone, which is exactly what makes ALWAYS usable on a mixed tree; and no range
     * check here, so ALWAYS really is unbounded (a user may deliberately promote values AUTO would refuse).
     * The ROOT is skipped, matching {@link #internalNamesLookLikeConfidenceValues}: it has no branch above it.
     */
    static int promoteNumericInternalLabels(final Phylogeny phy) {
        int promoted = 0;
        for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (n.isExternal() || n.isRoot() || n.getBranchData().isHasConfidences()) {
                continue;
            }
            final String name = n.getName();
            if (ForesterUtil.isEmpty(name)) {
                continue;
            }
            final double d;
            try {
                d = Double.parseDouble(name.trim());
            }
            catch (final NumberFormatException e) {
                continue; // a real clade name -- leave it
            }
            if (!Double.isFinite(d) || (d < 0.0)) {
                continue;
            }
            n.getBranchData().addConfidence(new Confidence(d, ""));
            n.setName("");
            ++promoted;
        }
        return promoted;
    }

    /**
     * Strips surrounding {@code [ ]} from internal node names (e.g. {@code "[90]"} &rarr; {@code "90"}) so
     * the bracketed support form is convertible by {@link #promoteNumericInternalLabels}, which parses the
     * bare name. No-op on names without brackets or on external nodes.
     */
    public final static void stripBracketsFromInternalNames(final Phylogeny phy) {
        for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if (n.isExternal()) {
                continue;
            }
            final String name = n.getName();
            if ((name != null) && (name.length() >= 2) && (name.charAt(0) == '[')
                    && (name.charAt(name.length() - 1) == ']')) {
                n.setName(name.substring(1, name.length() - 1).trim());
            }
        }
    }

    final public static void launchWebBrowser(final URI uri, final String frame_name) throws IOException {
        boolean no_desktop = false;
        try {
            if (Desktop.isDesktopSupported()) {
                final Desktop dt = Desktop.getDesktop();
                dt.browse(uri);
            } else {
                no_desktop = true;
            }
        } catch (final Exception ex) {
            ex.printStackTrace();
            no_desktop = true;
        } catch (final Error er) {
            er.printStackTrace();
            no_desktop = true;
        }
        if (no_desktop) {
            System.out.println("desktop not supported");
            try {
                openUrlInWebBrowser(uri.toString());
            } catch (final Exception e) {
                throw new IOException(e);
            }
        }
    }

    public static Set<Taxonomy> obtainAllDistinctTaxonomies(final PhylogenyNode node) {
        final List<PhylogenyNode> descs = node.getAllExternalDescendants();
        final Set<Taxonomy> tax_set = new HashSet<Taxonomy>();
        for (final PhylogenyNode n : descs) {
            if (n.getNodeData().isHasTaxonomy() && !n.getNodeData().getTaxonomy().isEmpty()) {
                tax_set.add(n.getNodeData().getTaxonomy());
            }
        }
        return tax_set;
    }

    public final static void printWarningMessage(final String name, final String message) {
        System.out.println("[" + name + "] > " + message);
    }

    /**
     * Whether a command-line argument is the (removed) configuration-file option: {@code -c} or
     * {@code -config}, with or without an attached {@code =value}. Configuration files are no
     * longer supported, so the launcher uses this to reject the option with a hard exit.
     */
    public final static boolean isConfigFileOption(final String arg) {
        if (ForesterUtil.isEmpty(arg)) {
            return false;
        }
        final String a = arg.trim().toLowerCase(Locale.ROOT);
        return a.equals("-c") || a.equals("-config") || a.startsWith("-c=") || a.startsWith("-config=");
    }

    final public static Phylogeny[] readPhylogeniesFromUrl(final URL url,
                                                           final boolean phyloxml_validate_against_xsd,
                                                           final boolean replace_underscores,
                                                           final Options.CONFIDENCE_FROM_INTERNAL_LABELS confidence_policy,
                                                           final TAXONOMY_EXTRACTION taxonomy_extraction,
                                                           final boolean midpoint_reroot)
            throws FileNotFoundException, IOException {
        final PhylogenyParser parser;
        boolean nhx_or_nexus = false;
        if (url.getHost().toLowerCase().indexOf("tolweb") >= 0) {
            parser = new TolParser();
        } else {
            parser = ParserUtils.createParserDependingOnUrlContents(url, phyloxml_validate_against_xsd);
            if (parser instanceof NHXParser) {
                nhx_or_nexus = true;
                final NHXParser nhx = (NHXParser) parser;
                nhx.setReplaceUnderscores(replace_underscores);
                nhx.setIgnoreQuotes(false);
                nhx.setTaxonomyExtraction(taxonomy_extraction);
            } else if (parser instanceof NexusPhylogeniesParser) {
                nhx_or_nexus = true;
                final NexusPhylogeniesParser nex = (NexusPhylogeniesParser) parser;
                nex.setReplaceUnderscores(replace_underscores);
                nex.setIgnoreQuotes(false);
            }
        }
        AptxUtil.printAppletMessage("Archaeopteryx", "parser is " + parser.getName());
        Phylogeny[] phys = null;
        try {
            phys = ForesterUtil.readPhylogeniesFromUrl(url, parser);
        } catch (final KeyManagementException e) {
            throw new IOException(e.getMessage());
        } catch (final NoSuchAlgorithmException e) {
            throw new IOException(e.getMessage());
        }
        if (phys != null) {
            applyInternalLabelPolicy(phys, nhx_or_nexus, confidence_policy);
            HeightDateConverter.convertHeightsToDates(phys);
            BranchLengthDateConverter.dateTreesFromBranchLengths(phys);
            if (midpoint_reroot) {
                for (final Phylogeny phy : phys) {
                    PhylogenyMethods.midpointRoot(phy);
                    PhylogenyMethods.orderAppearance(phy.getRoot(), true, true, DESCENDANT_SORT_PRIORITY.NODE_NAME);
                }
            }
        }
        return phys;
    }

    final public static void showErrorMessage(final Component parent, final String error_msg) {
        printAppletMessage(AptxConstants.PRG_NAME, error_msg);
        JOptionPane.showMessageDialog(parent,
                error_msg,
                "[" + AptxConstants.PRG_NAME + " " + AptxConstants.VERSION + "] Error",
                JOptionPane.ERROR_MESSAGE);
    }




    final private static void openUrlInWebBrowser(final String url)
            throws IOException, ClassNotFoundException, SecurityException, NoSuchMethodException,
            IllegalArgumentException, IllegalAccessException, InvocationTargetException, InterruptedException {
        final String os = System.getProperty("os.name");
        final Runtime runtime = Runtime.getRuntime();
        if (os.toLowerCase().startsWith("win")) {
            Runtime.getRuntime().exec("rundll32 url.dll,FileProtocolHandler " + url);
        } else if (ForesterUtil.isMac()) {
            final Class<?> file_mgr = Class.forName("com.apple.eio.FileManager");
            final Method open_url = file_mgr.getDeclaredMethod("openURL", new Class[]{String.class});
            open_url.invoke(null, new Object[]{url});
        } else {
            final String[] browsers = {"firefox", "opera", "konqueror", "mozilla", "netscape", "epiphany"};
            String browser = null;
            for (int i = 0; (i < browsers.length) && (browser == null); ++i) {
                if (runtime.exec(new String[]{"which", browsers[i]}).waitFor() == 0) {
                    browser = browsers[i];
                }
            }
            if (browser == null) {
                throw new IOException("could not find a web browser to open [" + url + "] in");
            } else {
                runtime.exec(new String[]{browser, url});
            }
        }
    }

    final static void addPhylogeniesToTabs(final Phylogeny[] phys,
                                           final String default_name,
                                           final String full_path,
                                           final Configuration configuration,
                                           final MainPanel main_panel) {
        if (phys.length > AptxConstants.MAX_TREES_TO_LOAD) {
            JOptionPane.showMessageDialog(main_panel,
                    "Attempt to load " + phys.length
                            + " phylogenies,\ngoing to load only the first "
                            + AptxConstants.MAX_TREES_TO_LOAD,
                    AptxConstants.PRG_NAME + " more than " + AptxConstants.MAX_TREES_TO_LOAD
                            + " phylogenies",
                    JOptionPane.WARNING_MESSAGE);
        }
        int i = 1;
        for (final Phylogeny phy : phys) {
            if (!phy.isEmpty()) {
                if (i <= AptxConstants.MAX_TREES_TO_LOAD) {
                    String my_name = "";
                    String my_name_for_file = "";
                    if (phys.length > 1) {
                        if (!ForesterUtil.isEmpty(default_name)) {
                            my_name = new String(default_name);
                        }
                        if (!ForesterUtil.isEmpty(full_path)) {
                            my_name_for_file = new String(full_path);
                        } else if (!ForesterUtil.isEmpty(default_name)) {
                            my_name_for_file = new String(default_name);
                        }
                        String suffix = "";
                        if (my_name_for_file.indexOf('.') > 0) {
                            suffix = my_name_for_file.substring(my_name_for_file.lastIndexOf('.'),
                                    my_name_for_file.length());
                            my_name_for_file = my_name_for_file.substring(0, my_name_for_file.lastIndexOf('.'));
                        }
                        if (!ForesterUtil.isEmpty(my_name_for_file)) {
                            my_name_for_file += "_";
                        }
                        if (!ForesterUtil.isEmpty(phy.getName())) {
                            my_name_for_file += phy.getName().replaceAll(" ", "_");
                        } else if (phy.getIdentifier() != null) {
                            final StringBuffer sb = new StringBuffer();
                            if (!ForesterUtil.isEmpty(phy.getIdentifier().getProvider())) {
                                sb.append(phy.getIdentifier().getProvider());
                                sb.append("_");
                            }
                            sb.append(phy.getIdentifier().getValue());
                            my_name_for_file += sb;
                        } else {
                            my_name_for_file += i;
                        }
                        if (!ForesterUtil.isEmpty(my_name) && ForesterUtil.isEmpty(phy.getName())
                                && (phy.getIdentifier() == null)) {
                            my_name = my_name + " [" + i + "]";
                        }
                        if (!ForesterUtil.isEmpty(suffix)) {
                            my_name_for_file += suffix;
                        }
                    } else {
                        if (!ForesterUtil.isEmpty(default_name)) {
                            my_name = new String(default_name);
                        }
                        my_name_for_file = "";
                        if (!ForesterUtil.isEmpty(full_path)) {
                            my_name_for_file = new String(full_path);
                        } else if (!ForesterUtil.isEmpty(default_name)) {
                            my_name_for_file = new String(default_name);
                        }
                        if (ForesterUtil.isEmpty(my_name_for_file)) {
                            if (!ForesterUtil.isEmpty(phy.getName())) {
                                my_name_for_file = new String(phy.getName()).replaceAll(" ", "_");
                            } else if (phy.getIdentifier() != null) {
                                final StringBuffer sb = new StringBuffer();
                                if (!ForesterUtil.isEmpty(phy.getIdentifier().getProvider())) {
                                    sb.append(phy.getIdentifier().getProvider());
                                    sb.append("_");
                                }
                                sb.append(phy.getIdentifier().getValue());
                                my_name_for_file = new String(sb.toString().replaceAll(" ", "_"));
                            }
                        }
                    }
                    main_panel.addPhylogenyInNewTab(phy, configuration, my_name, full_path);
                    main_panel.getCurrentTreePanel().setTreeFile(new File(my_name_for_file));
                    lookAtSomeTreePropertiesForAptxControlSettings(phy, main_panel.getControlPanel());
                    ++i;
                }
            }
        }
    }



    // Returns true if the specified format name can be written
    final static boolean canWriteFormat(final String format_name) {
        final Iterator<ImageWriter> iter = ImageIO.getImageWritersByFormatName(format_name);
        return iter.hasNext();
    }




    /**
     * The index in {@code choices} (as a rank chooser lists them) whose bare rank equals
     * {@code bare_rank}, or {@code -1} if none. A choice may carry a "(count) (coverage)" suffix while
     * {@code bare_rank} is the plain rank, so each choice is compared by its prefix before " (". Used to
     * pre-select the last-used rank in the "Annotate Clades by Rank" chooser. Case-insensitive.
     */
    /** Whether {@code list} holds {@code s}, case aside (a rank name, however the file spells it). */
    final static boolean containsIgnoreCase(final java.util.List<String> list, final String s) {
        for (final String x : list) {
            if (x.equalsIgnoreCase(s)) {
                return true;
            }
        }
        return false;
    }

    final static int indexOfRank(final String[] choices, final String bare_rank) {
        if ((choices == null) || ForesterUtil.isEmpty(bare_rank)) {
            return -1;
        }
        for (int i = 0; i < choices.length; ++i) {
            final String c = choices[i];
            final int paren = c.indexOf('(');
            final String bare = (paren > 0) ? c.substring(0, paren).trim() : c.trim();
            if (bare.equalsIgnoreCase(bare_rank)) {
                return i;
            }
        }
        return -1;
    }

    /**
     * Coverage as a percent label: "0%" when nothing is covered, "&lt;1%" when a nonzero-but-tiny
     * fraction would round down to 0 (so a rank that does color something never reads as 0%),
     * otherwise the rounded whole percent (e.g. "60%").
     */
    final static String coveragePercentLabel(final Integer covered, final int total_external) {
        if ((total_external <= 0) || (covered == null) || (covered <= 0)) {
            return "0%";
        }
        final long pct = Math.round((100.0 * covered) / total_external);
        return (pct < 1) ? "<1%" : (pct + "%");
    }


    /** Outcome of a "Delete/Retain Selected Nodes" request; OK means the prune may proceed. */
    static enum NodePruningOutcome {
        NO_TREE,         // no tree, or fewer than two external nodes -- nothing meaningful to prune
        NO_SELECTION,    // no external nodes are selected
        WOULD_REMOVE_ALL,// the prune would leave an empty tree
        OK
    }

    /**
     * Decides what "Delete Selected Nodes" / "Retain Selected Nodes" should do, given the tree's
     * external-node count, how many external nodes are selected, and whether we are deleting (vs.
     * retaining). Pure decision that drives the warning dialogs in MainFrame.deleteSelectedNodes.
     */
    final static NodePruningOutcome nodePruningOutcome(final int external_count, final int selected_external,
                                                       final boolean delete) {
        if (external_count < 2) {
            return NodePruningOutcome.NO_TREE;
        }
        if (selected_external < 1) {
            return NodePruningOutcome.NO_SELECTION;
        }
        final int remaining = delete ? (external_count - selected_external) : selected_external;
        return (remaining < 1) ? NodePruningOutcome.WOULD_REMOVE_ALL : NodePruningOutcome.OK;
    }

    /**
     * Internal, non-root branches whose (maximum) support value is below {@code threshold} -- the
     * branches the "Collapse Weakly-Supported Branches" tool would permanently collapse into
     * polytomies. External nodes and the root are never candidates. MAD ancestor deviations are not
     * support, so a branch carrying only those is not a candidate either.
     */
    final static List<PhylogenyNode> branchesToCollapseByConfidence(final Phylogeny phy, final double threshold) {
        final List<PhylogenyNode> result = new ArrayList<PhylogenyNode>();
        if ((phy != null) && !phy.isEmpty()) {
            for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if (!n.isExternal() && !n.isRoot()) {
                    boolean has_support = false;
                    double max = 0;
                    for (final Confidence c : n.getBranchData().getConfidences()) {
                        if (!PhylogenyMethods.isMadConfidence(c)) {
                            has_support = true;
                            if (c.getValue() > max) {
                                max = c.getValue();
                            }
                        }
                    }
                    if (has_support && (max < threshold)) {
                        result.add(n);
                    }
                }
            }
        }
        return result;
    }

    /**
     * Internal, non-root branches whose branch length is present and below {@code threshold} -- the
     * branches the "Collapse Short Branches" tool would permanently collapse into polytomies.
     */
    final static List<PhylogenyNode> branchesToCollapseByBranchLength(final Phylogeny phy, final double threshold) {
        final List<PhylogenyNode> result = new ArrayList<PhylogenyNode>();
        if ((phy != null) && !phy.isEmpty()) {
            for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if (!n.isExternal() && !n.isRoot()) {
                    final double bl = n.getDistanceToParent();
                    if ((bl != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT) && (bl < threshold)) {
                        result.add(n);
                    }
                }
            }
        }
        return result;
    }



    static synchronized String[] getAvailableFontFamiliesSorted() {
        if ( _available_font_families_sorted == null ) {
            final String[] families = GraphicsEnvironment.getLocalGraphicsEnvironment().getAvailableFontFamilyNames();
            Arrays.sort( families );
            _available_font_families_sorted = families;
        }
        return _available_font_families_sorted;
    }

    /** Discards the cached available-font list so the next access rebuilds it (call after registering fonts). */
    static synchronized void refreshAvailableFontFamilies() {
        _available_font_families_sorted = null;
    }


    /**
     * The P/A/C display type to open a BRANCH-LENGTH tree in, honoring the user's persisted preference
     * ({@code preferred}, default UNALIGNED_PHYLOGRAM) while respecting the data: a phylogram type is used only
     * when the tree is mostly branch-lengthed; a near-length-less tree (or an explicit CLADOGRAM preference) opens
     * as a cladogram. Callers gate this on the tree actually having branch lengths (a length-less tree is always a
     * cladogram -- a phylogram is meaningless without lengths). Pure, so it is headless-testable.
     */
    final static Options.PHYLOGENY_DISPLAY_TYPE preferredDisplayTypeForBranchLengthTree(final boolean has_mostly_bl,
            final Options.PHYLOGENY_DISPLAY_TYPE preferred) {
        if (has_mostly_bl && (preferred != Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM)) {
            return preferred;
        }
        return Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM;
    }

    final static void lookAtRealBranchLengthsForAptxControlSettings(final Phylogeny t, final ControlPanel cp) {
        if ((t != null) && !t.isEmpty()) {
            final boolean has_bl = AptxUtil.isHasAtLeastOneBranchLengthLargerThanZero(t);
            if (!has_bl) {
                cp.setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                cp.setDrawPhylogramEnabled(false);
            } else {
                final boolean has_all_bl = AptxUtil.isHasNoBranchLengthSmallerThanZero(t);
                if (has_all_bl) {
                    // now fully branch-lengthed (e.g. after a node edit): open in the persisted P/A/C preference
                    cp.setTreeDisplayType(cp.getOptions().getPhylogenyDisplayType());
                }
                if (cp.getDisplayAsUnalignedPhylogramRb() != null) {
                    cp.setDrawPhylogramEnabled(true);
                }
            }
        }
    }

    /**
     * The load-time guesses: display settings derived from what the tree carries (no branch lengths: a cladogram;
     * support values or events: shown; branch colours or widths, domains, an alignment: switched on; ...).
     * <p>
     * <b>A saved figure wins.</b> Its tab took the figure as it was added ({@link MainPanel#addPhylogenyInNewTab}),
     * and every guess below leaves alone a setting that figure names ({@link FigureSpec#names}), so a tree reopens
     * as it was saved -- a tree saved with its confidence values off no longer reopens with them on, nor an aligned
     * phylogram as the user's default. The one exception: a tree with no branch lengths opens as a cladogram
     * whatever its figure says, since there is nothing to draw a phylogram with. Settings a figure does not carry
     * (the node-age and fossil bars, tip images) are guessed as for any tree.
     */
    final static void lookAtSomeTreePropertiesForAptxControlSettings(final Phylogeny t, final ControlPanel cp) {
        if ((t != null) && !t.isEmpty()) {
            final FigureSpec figure = FigureSpec.readFrom(t);
            final boolean has_bl = AptxUtil.isHasAtLeastOneBranchLengthLargerThanZero(t);
            if (!has_bl) {
                cp.setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                cp.setDrawPhylogramEnabled(false);
            }
            // through setCheckbox, not the bare widget: the paint reads the TAB's copy, and the later guess whose push
            // used to carry a bare widget change onto the tab does not run when the figure names that one
            if (!figureNames(figure, DisplayOption.USE_STYLE)
                    && t.getFirstExternalNode().getBranchData().getBranchColor() != null
                    && cp.getUseVisualStylesCb() != null) {
                cp.setCheckbox(DisplayOption.USE_STYLE, true);
            }
            if (!figureNames(figure, DisplayOption.WIDTH_BRANCHES)
                    && t.getFirstExternalNode().getBranchData().getBranchWidth() != null
                    && t.getFirstExternalNode().getBranchData().getBranchWidth()
                    .getValue() != BranchWidth.BRANCH_WIDTH_DEFAULT_VALUE
                    && cp.getUseBranchWidthsCb() != null) {
                cp.setCheckbox(DisplayOption.WIDTH_BRANCHES, true);
            }
            if (DisplayOption.DISPLAY_AS_PHYLOGRAM.isGuessedByDefault()) {
                if (cp.getDisplayAsAlignedPhylogramRb() != null) {
                    if (has_bl) {
                        // open the tree in the user's persisted P/A/C preference (default UNALIGNED_PHYLOGRAM), gated
                        // on the branch lengths -- so a restored "A"/"C" choice survives a restart
                        if (!figureNames(figure, DisplayOption.DISPLAY_AS_PHYLOGRAM)) {
                            cp.setTreeDisplayType(AptxUtil.preferredDisplayTypeForBranchLengthTree(
                                    AptxUtil.isMostlyMeasuredForPhylogram(t),
                                    cp.getOptions().getPhylogenyDisplayType()));
                        }
                        cp.setDrawPhylogramEnabled(true);
                    } else {
                        cp.setTreeDisplayType(Options.PHYLOGENY_DISPLAY_TYPE.CLADOGRAM);
                    }
                }
            }
            if (DisplayOption.WRITE_CONFIDENCE_VALUES.isGuessedByDefault()
                    && !figureNames(figure, DisplayOption.WRITE_CONFIDENCE_VALUES)) {
                if (cp.getWriteConfidenceCb() != null) {
                    if (AptxUtil.isHasAtLeastOneBranchWithSupportValues(t)) {
                        cp.setCheckbox(DisplayOption.WRITE_CONFIDENCE_VALUES, true);
                    } else {
                        cp.setCheckbox(DisplayOption.WRITE_CONFIDENCE_VALUES, false);
                    }
                }
            }
            if (DisplayOption.WRITE_EVENTS.isGuessedByDefault() && !figureNames(figure, DisplayOption.WRITE_EVENTS)) {
                if (cp.getShowEventsCb() != null) {
                    if (AptxUtil.isHasAtLeastNodeWithEvent(t)) {
                        cp.setCheckbox(DisplayOption.WRITE_EVENTS, true);
                    } else {
                        cp.setCheckbox(DisplayOption.WRITE_EVENTS, false);
                    }
                }
            }
            // A tree with domains: switch the "Domain Architectures" display on and fit it to screen,
            // so the domains are shown right away (most users would not find the checkbox otherwise).
            // A figure saved with the track ON gets the same (the track's width is not part of a figure), but not the
            // switch to radial labels when it names a direction. One saved with it OFF keeps it off, at the initial
            // width all the same, so ticking it later shows the track as a guessed one opens.
            if (AptxUtil.isHasAtLeastOneNodeWithDomainArchitecture(t)) {
                if (!figureNames(figure, DisplayOption.SHOW_DOMAIN_ARCHITECTURES)
                        || figure.shows(DisplayOption.SHOW_DOMAIN_ARCHITECTURES)) {
                    cp.showDomainArchitecturesFitted((figure == null) || !figure.namesLabelDirection());
                }
                else {
                    cp.fitInitialDomainWidth();
                }
                assignDomainPalette(t, cp.getMainPanel());
            }
            // "Node Age Bars (HPD)" and "Fossil Range Bars" are data-driven GLOBAL toggles (Options + a menu item),
            // so reconcile them to whether ANY currently-open tree carries the interval data -- a dated phylogram
            // with node-age HPD intervals (BEAST / BEAST X / TreeAnnotator) enables the HPD bars, a tree with fossil
            // TIP ranges (external <date> min/max = FAD/LAD) enables the fossil bars, and a session with no such tree
            // clears them. This is BIDIRECTIONAL (unlike the old ON-only auto-enable, which left an undated tab
            // showing the toggle checked) yet non-regressing: a still-open dated tree keeps the toggle on because it
            // is counted here too. Recomputed on each load; the last tree in a batch sees all tabs, so the final
            // state is authoritative. The paint path still gates each bar on a phylogram + branch lengths, so a
            // counted-but-branchless tree draws nothing.
            reconcileDataDrivenOverlayToggles(cp.getMainPanel());
            // A tree whose tips carry image references (a local path or URL in a node property / taxonomy <uri>) --
            // turn Tip Images on so the pictures show right away (data-driven, ON-only: it never forces the toggle off
            // on a tree without images, so a user who enabled it keeps it).
            if (TipImages.hasTipImages(t)) {
                cp.getMainPanel().getOptions().setShowTipImages(true);
            }
            // A tree whose tips carry an aligned molecular sequence opens WITHOUT the alignment beside it (Christian,
            // 2026-12-04, with archaeopteryx.js: the track takes most of the width, and the tree is what a reader
            // comes for). The "Sequence Alignment" checkbox is offered, unticked; a saved figure's show.SHOW_MSA=true
            // switches the track on (the shared load path applies the figure), and so does loading an alignment
            // (MainFrame, "show the alignment at once"). Until 0.11.208 this spot ticked the checkbox.
            // A tree of genomes -- tips carrying their genes as located sequences -- opens with its gene track, as in
            // archaeopteryx.js: the regions are what such a file is for. A saved figure that names the switch wins.
            if (!figureNames(figure, DisplayOption.SHOW_GENES)) {
                cp.setCheckbox(DisplayOption.SHOW_GENES, scanForDataPresence(t).contains(DisplayOption.SHOW_GENES));
            }
            // A tree that states events on its branches (mutations) opens with them written along the branches, as
            // in archaeopteryx.js. A saved figure that names the switch wins.
            if (!figureNames(figure, DisplayOption.SHOW_BRANCH_EVENTS)) {
                cp.setCheckbox(DisplayOption.SHOW_BRANCH_EVENTS,
                        scanForDataPresence(t).contains(DisplayOption.SHOW_BRANCH_EVENTS));
            }
            // Show only the Display Data checkboxes for which this tree actually has data.
            cp.updateDataCheckboxVisibility(true);
            // AUTO-COLOR (JS-authoritative): a tree opens coloured by THE FIRST CANDIDATE THAT IS NOT WIDE
            // (forester.js openingVisualization) in the two-priority order (a covered taxonomic rank above species
            // first, PropertyColorScheme), so tiers 0, 1, 3 and 4 can open a tree, each only when nothing above
            // it exists, and a wide field neither opens one nor blocks what sits below it. Only when nothing chose a
            // color already: a tab that carries a color keeps it, and a figure saved with the tree (applied BEFORE
            // this, as the tab is added) that says Color by is off keeps it off.
            if (cp.getOptions().isAutoColorNewTrees() && (cp.getMainPanel().getCurrentTreePanel() != null)
                    && (cp.getMainPanel().getCurrentTreePanel().getPhylogeny() == t)
                    && (cp.getMainPanel().getCurrentTreePanel().getColorByPropertyRef() == null)
                    && !cp.getMainPanel().getCurrentTreePanel().isColorByOffByFigure()) {
                final PropertyColorScheme.VisCandidate first = PropertyColorScheme
                        .openingVisualization(cp.getMainPanel().getCurrentTreePanel().getVisualizationCandidates());
                final String best = (first == null) ? null : first._ref;
                if (best != null) {
                    cp.getMainPanel().getCurrentTreePanel().setColorByPropertyRef(best);
                    cp.populateColorByPropertyBox();
                }
            }
        }
    }

    /** Whether the tree's saved figure (null: none) names {@code opt}, so a load-time guess must leave it alone. */
    private static boolean figureNames(final FigureSpec figure, final DisplayOption opt) {
        return (figure != null) && figure.names(opt);
    }

    /** Set the two data-driven global overlay toggles (Node Age HPD bars, Fossil Range bars) to whether ANY open tree
     *  carries the interval data they need -- so they enable for a dated / fossil tree and clear when none is open,
     *  without a still-open dated tree losing its bars. A branchless tree is not counted (the bars need a phylogram to
     *  draw, so counting it would only check a toggle that can't display anything). */
    static void reconcileDataDrivenOverlayToggles(final MainPanel main_panel) {
        if ((main_panel == null) || (main_panel.getOptions() == null)) {
            return;
        }
        boolean any_hpd = false;
        boolean any_fossil = false;
        for (final TreePanel tp : main_panel.getTreePanels()) {
            if ((tp == null) || (tp.getPhylogeny() == null)
                    || !isHasAtLeastOneBranchLengthLargerThanZero(tp.getPhylogeny())) {
                continue;
            }
            any_hpd |= isHasAtLeastOneInternalNodeWithDateInterval(tp.getPhylogeny())
                    || isHasSampledTipWithDateUncertainty(tp.getPhylogeny());
            any_fossil |= isHasFossilRanges(tp.getPhylogeny());
        }
        main_panel.getOptions().setShowHpdBars(any_hpd);
        main_panel.getOptions().setShowFossilRangeBars(any_fossil);
        final MainFrame mf = main_panel.getMainFrame();
        if (mf != null) {
            if (mf._show_hpd_bars_cbmi != null) {
                mf._show_hpd_bars_cbmi.setSelected(any_hpd);
            }
            if (mf._show_fossil_range_bars_cbmi != null) {
                mf._show_fossil_range_bars_cbmi.setSelected(any_fossil);
            }
        }
    }

    final static void openWebsite(final String url) throws IOException {
        try {
            AptxUtil.launchWebBrowser(new URI(url), AptxConstants.PRG_NAME);
        } catch (final Exception e) {
            throw new IOException(e);
        }
    }

    final static void outOfMemoryError(final OutOfMemoryError e) {
        System.err.println();
        System.err.println("Java memory allocation might be too small, try \"-Xmx2048m\" java command line option");
        System.err.println();
        e.printStackTrace();
        System.err.println();
        JOptionPane.showMessageDialog(null,
                "Java memory allocation might be too small, try \"-Xmx2048m\" java command line option"
                        + "\n\nError: " + e.getLocalizedMessage(),
                "Out of Memory Error [" + AptxConstants.PRG_NAME + " " + AptxConstants.VERSION
                        + "]",
                JOptionPane.ERROR_MESSAGE);
        if (MainFrameApplication.isLaunchedAsStandaloneApplication()) {
            System.exit(-1); // otherwise a host program, or a test, owns the JVM
        }
    }

    final static void printAppletMessage(final String applet_name, final String message) {
        System.out.println("[" + applet_name + "] > " + message);
    }

    final static void removeBranchColors(final Phylogeny phy) {
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            it.next().getBranchData().setBranchColor(null);
        }
    }

    final static void removeVisualStyles(final Phylogeny phy) {
        for (final PhylogenyNodeIterator it = phy.iteratorPreorder(); it.hasNext(); ) {
            it.next().getNodeData().setNodeVisualData(null);
        }
    }

    final static void unexpectedError(final Error e) {
        System.err.println();
        e.printStackTrace(System.err);
        System.err.println();
        final StringBuffer sb = new StringBuffer();
        for (final StackTraceElement s : e.getStackTrace()) {
            sb.append(s + "\n");
        }
        final boolean standalone = MainFrameApplication.isLaunchedAsStandaloneApplication();
        JOptionPane.showMessageDialog(null,
                "An unexpected (possibly severe) error has occured" + (standalone ? " - terminating" : "")
                        + ". \nPlease contact: "
                        + AptxConstants.AUTHOR_EMAIL + " \nError: " + e.getLocalizedMessage()
                        + "\n" + sb,
                "Unexpected Severe Error [" + AptxConstants.PRG_NAME + " "
                        + AptxConstants.VERSION + "]",
                JOptionPane.ERROR_MESSAGE);
        if (standalone) {
            System.exit(-1);
        }
    }

    final static void unexpectedException(final Exception e) {
        System.err.println();
        e.printStackTrace(System.err);
        System.err.println();
        final StringBuffer sb = new StringBuffer();
        for (final StackTraceElement s : e.getStackTrace()) {
            sb.append(s + "\n");
        }
        JOptionPane.showMessageDialog(null,
                "An unexpected exception has occured. \nPlease contact: "
                        + AptxConstants.AUTHOR_EMAIL + " \nException: " + e.getLocalizedMessage()
                        + "\n" + sb,
                "Unexpected Exception [" + AptxConstants.PRG_NAME + AptxConstants.VERSION + "]",
                JOptionPane.ERROR_MESSAGE);
    }



    final static String writePhylogenyToGraphicsFile(final String file_name,
                                                     int width,
                                                     int height,
                                                     final TreePanel tree_panel,
                                                     final ControlPanel ac,
                                                     final GraphicsExportType type,
                                                     final Options options)
            throws IOException {
        if ((type == GraphicsExportType.SVG) || (type == GraphicsExportType.EPS)) {
            // vector formats reuse the on-screen paint path through VectorGraphics2D; the raster setup below is
            // skipped entirely. A document-ready (light theme) render is applied inside when requested.
            return VectorGraphicsExporter.writePhylogenyToVectorGraphicsFile(file_name,
                    tree_panel,
                    width,
                    height,
                    (type == GraphicsExportType.SVG) ? VectorGraphicsExporter.Format.SVG
                            : VectorGraphicsExporter.Format.EPS,
                    options.isOutlineFontsInVectorExport(),
                    options.isGraphicsExportWhiteBackground());
        }
        final Phylogeny phylogeny = tree_panel.getPhylogeny();
        if ((phylogeny == null) || phylogeny.isEmpty()) {
            return "";
        }
        final File file = new File(file_name);
        if (file.isDirectory()) {
            throw new IOException("\"" + file_name + "\" is a directory");
        }
        if (options.isGraphicsExportVisibleOnly()) {
            final Rectangle visible = tree_panel.getVisibleRect();
            width = visible.width;
            height = visible.height;
        }
        // Transparent background only for PNG (the other raster formats can't carry an alpha channel).
        final BufferedImage buffered_img = renderPhylogenyToImage(width, height, tree_panel, options,
                type == GraphicsExportType.PNG, options.getRasterExportScale(),
                options.isGraphicsExportVisibleOnly());
        if (buffered_img == null) {
            return "";
        }
        if (type == GraphicsExportType.TIFF) {
            writeToTiff(file, buffered_img);
        } else if (type == GraphicsExportType.PNG) {
            // Embed physical resolution so the high-scale PNG drops into a document at its intended print size
            // rather than at a nominal 72 DPI (which would place a 4x export four times too large). The figure is
            // laid out in points (1 user-space unit = 1/72"), and the raster was rendered at N units-per-point,
            // so N*72 DPI. Recover the ACTUAL N from the image vs the logical width (the memory cap may have
            // reduced the requested scale), so the embedded DPI always matches the pixels actually written.
            final int effective_scale = Math.max(1, buffered_img.getWidth() / Math.max(1, width));
            writePngWithDpi(buffered_img, file, effective_scale * 72.0);
        } else {
            ImageIO.write(buffered_img, type.toString(), file);
        }
        System.gc();
        // Notional DPI = the effective scale x 72 (what a PNG embeds); drives the report's mm conversion for every
        // raster format. The tree_panel layout is the current on-screen one (set by the caller), so the font size +
        // dyna-hide state read for the report reflect what was actually rendered.
        final double effective_dpi = ((double) buffered_img.getWidth() / Math.max(1, width)) * 72.0;
        return formatExportReport(file.toString(), tree_panel, buffered_img.getWidth(), buffered_img.getHeight(),
                false, effective_dpi, false);
    }

    /**
     * Fixed-size ("export at exactly this size") graphics export: writes the tree to {@code file_name} at the exact
     * size described by {@code spec}. For vector formats (SVG/EPS) the page is exactly the spec's point size; for
     * raster (TIFF/PNG/JPG) the image is the spec's pixel size and a PNG carries the requested DPI. The tree is
     * laid out to FILL the target frame (fonts stay at their point size) and the prior on-screen layout is restored
     * afterwards -- see {@link TreePanel#layoutForExportSize} / {@link TreePanel#restoreLayoutAfterExport}. Always
     * the WHOLE tree: the visible-only export toggle does not apply to a fixed-size render.
     */
    final static String writePhylogenyToGraphicsFileAtSize(final String file_name,
                                                           final TreePanel tree_panel,
                                                           final GraphicsExportType type,
                                                           final Options options,
                                                           final ExportSizeSpec spec) throws IOException {
        final Phylogeny phylogeny = tree_panel.getPhylogeny();
        if ((phylogeny == null) || phylogeny.isEmpty()) {
            return "";
        }
        final int[] restore_token = tree_panel.layoutForExportSize(spec.layoutWidthPt(), spec.layoutHeightPt());
        try {
            if ((type == GraphicsExportType.SVG) || (type == GraphicsExportType.EPS)) {
                return VectorGraphicsExporter.writePhylogenyToVectorGraphicsFileExactSize(file_name,
                        tree_panel,
                        spec.layoutWidthPt(),
                        spec.layoutHeightPt(),
                        (type == GraphicsExportType.SVG) ? VectorGraphicsExporter.Format.SVG
                                : VectorGraphicsExporter.Format.EPS,
                        options.isOutlineFontsInVectorExport(),
                        options.isGraphicsExportWhiteBackground());
            }
            final File file = new File(file_name);
            if (file.isDirectory()) {
                throw new IOException("\"" + file_name + "\" is a directory");
            }
            final BufferedImage buffered_img = renderPhylogenyToImage(spec.layoutWidthPt(), spec.layoutHeightPt(),
                    tree_panel, options, type == GraphicsExportType.PNG, spec.rasterScale(), false);
            if (buffered_img == null) {
                return "";
            }
            // The DPI to embed/report: derive it from the ACTUAL image vs the point-space layout width
            // (image / layoutPt * 72). This equals the requested spec.dpi() in the normal case, but stays HONEST if
            // the ~100 MP memory cap reduced the image below the requested pixel size (then the physical size is
            // preserved: image / effective_dpi = layoutPt/72 = the requested inches).
            final double effective_dpi = ((double) buffered_img.getWidth() / Math.max(1, spec.layoutWidthPt())) * 72.0;
            if (type == GraphicsExportType.TIFF) {
                writeToTiff(file, buffered_img);
            } else if (type == GraphicsExportType.PNG) {
                writePngWithDpi(buffered_img, file, effective_dpi);
            } else {
                ImageIO.write(buffered_img, type.toString(), file);
            }
            System.gc();
            // build the report while the export layout is still active (font size + dyna-hide state), before restore
            return formatExportReport(file.toString(), tree_panel, buffered_img.getWidth(), buffered_img.getHeight(),
                    false, effective_dpi, true);
        } finally {
            tree_panel.restoreLayoutAfterExport(restore_token);
        }
    }

    /**
     * Re-renders the tree into a raster image -- a true re-render at the same logical coordinates, not pixel
     * doubling -- honoring the antialias option. {@code render_scale} multiplies the canvas (1 = screen
     * resolution; both the file export and the clipboard copy pass the user's raster-export scale); the effective
     * scale is capped -- reduced toward 1 for a very large figure -- so a huge figure x a high multiplier can't
     * blow up memory (so the actual output scale may be less than requested). {@code visible_only} renders
     * just the current viewport rectangle instead of the whole figure. The image carries an alpha channel only
     * when {@code allow_transparent} and the transparent-background option are both on (i.e. PNG export);
     * otherwise it is opaque, which pastes and prints cleanly. Returns null when there is no tree to draw or the
     * target size is empty. Shared by the raster file export and the "Copy Image to Clipboard" action.
     */
    final static BufferedImage renderPhylogenyToImage(int width,
                                                      int height,
                                                      final TreePanel tree_panel,
                                                      final Options options,
                                                      final boolean allow_transparent,
                                                      final double render_scale,
                                                      final boolean visible_only) {
        final Phylogeny phylogeny = tree_panel.getPhylogeny();
        if ((phylogeny == null) || phylogeny.isEmpty()) {
            return null;
        }
        final RenderingHints rendering_hints = new RenderingHints(RenderingHints.KEY_RENDERING,
                RenderingHints.VALUE_RENDER_QUALITY);
        rendering_hints.put(RenderingHints.KEY_COLOR_RENDERING, RenderingHints.VALUE_COLOR_RENDER_QUALITY);
        if (options.isAntialiasExport()) {
            rendering_hints.put(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
            rendering_hints.put(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        } else {
            rendering_hints.put(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_OFF);
            rendering_hints.put(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_OFF);
        }
        Rectangle visible = null;
        if (visible_only) {
            visible = tree_panel.getVisibleRect();
            width = visible.width;
            height = visible.height;
        }
        if ((width <= 0) || (height <= 0)) {
            return null; // nothing to draw into (e.g. an un-laid-out panel)
        }
        // Cap the effective scale so a large figure x a high multiplier can't blow up memory (~100 MP /
        // 400 MB ceiling); normal-sized figures keep the requested scale.
        // The scale can be FRACTIONAL for a fixed-size export (dpi/72, e.g. 300/72 = 4.166...); the ordinary
        // raster-export multiplier is an integer (which widens to a whole double, so that path is unchanged). The
        // output image is round(width*scale) x round(height*scale).
        double scale = (render_scale < 1.0) ? 1.0 : render_scale;
        final long max_export_pixels = 100_000_000L;
        while ((scale > 1.0)
                && (((long) Math.round(width * scale) * (long) Math.round(height * scale)) > max_export_pixels)) {
            scale = Math.max(1.0, scale - 1.0);
        }
        // Last resort: if even at the floored scale the BASE layout alone (width x height) exceeds the cap -- an
        // absurdly large fixed-size request, which the ordinary scale-only loop above can't shrink -- downscale
        // BELOW 1.0 so the image can't blow up memory. The figure comes out smaller than requested rather than
        // OOM; the completion report + embedded DPI use the ACTUAL image size, so it stays self-consistent.
        if ((((long) width * height) > max_export_pixels)) {
            scale = Math.min(scale, Math.sqrt((double) max_export_pixels / ((double) width * height)));
        }
        final int out_w = (int) Math.round(width * scale);
        final int out_h = (int) Math.round(height * scale);
        final boolean transparent = allow_transparent && options.isTransparentExportBackground();
        final BufferedImage buffered_img = new BufferedImage(out_w, out_h,
                transparent ? BufferedImage.TYPE_INT_ARGB : BufferedImage.TYPE_INT_RGB);
        // Keep the base context so BOTH it and any derived (translated) context are disposed -- even if
        // paintPhylogeny throws -- otherwise the base Graphics2D leaks native resources on the visible-only path.
        final Graphics2D base_g2d = buffered_img.createGraphics();
        base_g2d.setRenderingHints(rendering_hints);
        if (scale != 1.0) {
            base_g2d.scale(scale, scale);
        }
        int x = 0;
        int y = 0;
        Graphics2D g2d = base_g2d;
        if (visible != null) {
            g2d = (Graphics2D) base_g2d.create(-visible.x, -visible.y, visible.width, visible.height);
            g2d.setClip(null);
            x = visible.x;
            y = visible.y;
        }
        // A white-background export/copy must be document-ready, not just white behind the (theme-colored) ink:
        // a dark-theme figure painted on white would be light-on-white / invisible, and the legend box would keep
        // its dark fill. So render the whole figure in the LIGHT theme (see ExportTheme). Not when transparent
        // (there the user wants alpha + the on-screen ink).
        final ExportTheme export_theme = ExportTheme.applyIf(tree_panel,
                !transparent && options.isGraphicsExportWhiteBackground());
        tree_panel.setExportTransparentBackground(transparent);
        try {
            if (!transparent) {
                // The page in DEVICE pixels first, in the colour the paint is about to fill it with. The paint fills
                // width x height in its own (scaled) space, and round(width * scale) can be a fraction of a pixel
                // more than that: 369 pt at 150 dpi is 768.75 px in a 769 px image, and the last row was the fill
                // blended over the image's initial black -- a grey line along the bottom of a 130 mm export.
                final Graphics2D page = buffered_img.createGraphics();
                page.setColor(options.isExportBlackAndWhite() ? Color.WHITE
                        : tree_panel.getTreeColorSet().getBackgroundColor());
                page.fillRect(0, 0, out_w, out_h);
                page.dispose();
            }
            tree_panel.paintPhylogeny(g2d, false, true, width, height, x, y);
        } finally {
            tree_panel.setExportTransparentBackground(false);
            export_theme.restore();
            if (g2d != base_g2d) {
                g2d.dispose();
            }
            base_g2d.dispose();
        }
        return buffered_img;
    }

    /**
     * Renders the current tree to an opaque raster image and puts it on {@code clipboard} as
     * {@link java.awt.datatransfer.DataFlavor#imageFlavor}, ready to paste into a document or slide. Renders the
     * WHOLE figure (ignores the visible-only export toggle so a copy is always the full tree) at the user's
     * raster-export scale -- the same publication-quality knob the file export uses -- so a paste is crisp rather
     * than screen-soft; the shared 100 MP cap in {@link #renderPhylogenyToImage} keeps a huge figure x a high
     * multiplier from blowing up memory (a very large tree copies at a reduced scale, so it may not reach the full
     * requested resolution). Opaque on purpose: a transparent clipboard image pastes with a black box
     * in many applications. Returns false (nothing written) when there is no tree to copy or it has no drawable size.
     */
    final static boolean copyPhylogenyImageToClipboard(final TreePanel tree_panel,
                                                       final Options options,
                                                       final Clipboard clipboard,
                                                       final ClipboardOwner owner) {
        if (tree_panel == null) {
            return false;
        }
        final Phylogeny phylogeny = tree_panel.getPhylogeny();
        if ((phylogeny == null) || phylogeny.isEmpty()) {
            return false;
        }
        tree_panel.calcParametersForPainting(tree_panel.getWidth(), tree_panel.getHeight());
        // raster-export scale + visible_only=false: a full-tree image at the user's publication export quality
        // (not screen-soft scale 1); renderPhylogenyToImage's 100 MP cap protects memory for large figures.
        final BufferedImage img = renderPhylogenyToImage(tree_panel.getWidth(), tree_panel.getHeight(), tree_panel,
                options, false, options.getRasterExportScale(), false);
        if (img == null) {
            return false;
        }
        clipboard.setContents(new ImageSelection(img), owner);
        return true;
    }

    final static void writeToTiff(final File file, final BufferedImage image) throws IOException {
        ImageIO.write(image, "TIFF", file);
    }

    /**
     * Writes {@code image} as a PNG carrying a physical resolution of {@code dpi} (a pHYs chunk), so it opens/pastes
     * at the intended print size instead of a nominal 72 DPI. Best-effort about the metadata only: if the PNG writer
     * cannot attach it, the image is still written (just without the resolution hint) rather than failing the export.
     * Writes the NATIVE pHYs (pixels-per-meter) rather than the standard-format pixel size, whose standard-to-native
     * conversion is unreliable across JDKs: pixels/meter = round(dpi / 0.0254).
     */
    static void writePngWithDpi(final BufferedImage image, final File file, final double dpi) throws IOException {
        final Iterator<ImageWriter> writers = ImageIO.getImageWritersByFormatName("png");
        if (!writers.hasNext()) {
            ImageIO.write(image, "png", file); // no PNG writer available: write plain
            return;
        }
        final ImageWriter writer = writers.next();
        // Write through a TRUNCATING output stream (Files.newOutputStream truncates an existing file): unlike
        // ImageIO.write(image, fmt, File) -- which deletes the target first -- ImageIO.createImageOutputStream(File)
        // opens read/write WITHOUT truncating, so overwriting a larger PNG with a smaller one would leave stale
        // trailing bytes and corrupt the file. Closing order (ios first, then out) flushes the image before the
        // file is finalized.
        try (final OutputStream out = Files.newOutputStream(file.toPath());
                final ImageOutputStream ios = ImageIO.createImageOutputStream(out)) {
            final ImageWriteParam param = writer.getDefaultWriteParam();
            final IIOMetadata meta = writer
                    .getDefaultImageMetadata(ImageTypeSpecifier.createFromRenderedImage(image), param);
            IIOImage output = new IIOImage(image, null, meta);
            final String format = (meta != null) ? meta.getNativeMetadataFormatName() : null;
            if ((meta != null) && !meta.isReadOnly() && (format != null)) {
                final int pixels_per_meter = (int) Math.round(dpi / 0.0254);
                final IIOMetadataNode phys = new IIOMetadataNode("pHYs");
                phys.setAttribute("pixelsPerUnitXAxis", Integer.toString(pixels_per_meter));
                phys.setAttribute("pixelsPerUnitYAxis", Integer.toString(pixels_per_meter));
                phys.setAttribute("unitSpecifier", "meter");
                final IIOMetadataNode root = new IIOMetadataNode(format);
                root.appendChild(phys);
                try {
                    meta.mergeTree(format, root);
                }
                catch (final Exception e) {
                    output = new IIOImage(image, null, null); // metadata rejected: fall back to no resolution hint
                }
            }
            writer.setOutput(ios);
            writer.write(null, output, param);
        }
        finally {
            writer.dispose();
        }
    }

    /**
     * Builds the multi-line "Graphics Export" completion report shown to the user, one fact per line: the file,
     * the output size in pixels (raster) or points (vector), the physical size in mm, whether a fixed size was
     * used, the font size actually rendered, and -- when it applies -- a warning that some labels were hidden by
     * "Dyna Hide" at this size. {@code dim1}/{@code dim2} are px for a raster export or points for a vector one;
     * {@code dpi} converts them to mm ({@code dim/dpi*25.4}; pass 72 for a vector point size). The font size and
     * the dyna-hide state are read from {@code tp}, so this must be called while the export layout is still active
     * (before any restore).
     */
    static String formatExportReport(final String file, final TreePanel tp, final int dim1, final int dim2,
                                     final boolean vector, final double dpi, final boolean fixed_size) {
        final double mm_w = (dpi > 0) ? ((dim1 / dpi) * 25.4) : 0;
        final double mm_h = (dpi > 0) ? ((dim2 / dpi) * 25.4) : 0;
        final int font_size = tp.getMainPanel().getTreeFontSet().getLargeFont().getSize();
        final boolean labels_hidden = tp.labelsDynamicallyHidden();
        final StringBuilder sb = new StringBuilder();
        sb.append(file).append('\n').append('\n');
        if (vector) {
            sb.append("Page size:  ").append(dim1).append(" × ").append(dim2).append(" pt\n");
        } else {
            sb.append("Image size: ").append(dim1).append(" × ").append(dim2).append(" px @ ")
                    .append((int) Math.round(dpi)).append(" DPI\n");
        }
        sb.append("Physical:   ").append(mmString(mm_w)).append(" × ").append(mmString(mm_h)).append(" mm\n");
        sb.append("Fixed size: ").append(fixed_size ? "yes" : "no").append('\n');
        sb.append("Font size:  ").append(font_size).append(" pt");
        if (labels_hidden) {
            // plain "Warning:" (not a ⚠ glyph) so it can't render as tofu in the JOptionPane's L&F font
            sb.append('\n').append("Warning: some labels were hidden by \"Auto-hide Labels\" to avoid overlap at this size.");
        }
        return sb.toString();
    }

    /** A physical dimension in mm: near-integer values print without a decimal (the 0.15 mm snap hides the
     *  point-vs-pixel quantization, so a round request like 120 mm reads "120" on both the vector and raster
     *  paths), else one decimal place. */
    private static String mmString(final double mm) {
        if (Math.abs(mm - Math.rint(mm)) < 0.15) {
            return Long.toString(Math.round(mm));
        }
        return String.format(java.util.Locale.ROOT, "%.1f", mm);
    }

    final static Map<String, Integer> getRankCounts(final Phylogeny tree) {
        final Map<String, Integer> present_ranks = new HashMap<String, Integer>();
        if ((tree != null) && !tree.isEmpty()) {
            for (final PhylogenyNodeIterator it = tree.iteratorPostorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                // count every non-root node carrying the rank -- including external nodes, since
                // species (and other low ranks) live on leaves and the colorizer anchors on them too;
                // skipping leaves here undercounted those ranks (e.g. "species (3)" vs. many colored).
                if (!n.isRoot() && n.getNodeData().isHasTaxonomy()
                        && (RankVocabulary.key(n.getNodeData().getTaxonomy().getRank()) != null)) {
                    // counted by the joint rank KEY ("Sub-Species" and "ssp." are one rank; strain, other and
                    // unknown are no rank), shown under the canonical spelling where there is one
                    final String key = RankVocabulary.key(n.getNodeData().getTaxonomy().getRank());
                    final String rank = (RankVocabulary.label(key) != null) ? RankVocabulary.label(key) : key;
                    if (present_ranks.containsKey(rank)) {
                        present_ranks.put(rank, present_ranks.get(rank) + 1);
                    } else {
                        present_ranks.put(rank, 1);
                    }
                }
            }
        }
        return present_ranks;
    }
}
