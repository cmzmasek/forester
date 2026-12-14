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

import java.awt.Dimension;
import java.awt.GraphicsEnvironment;
import java.awt.Rectangle;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.Arrays;
import java.util.List;
import java.util.Map;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Taxonomy;

/**
 * The legend STRIP ({@code TreePanel.legendStripPlan}): in a fixed-size export of a rectangular root-left tree whose
 * legend column is given up even with the legend drawn smaller, the right-edge legends go to a band across the
 * bottom of the page, below the tree and the bands pinned under it -- instead of lying over the tree (on the demo
 * trees with a legend, 12 of 42 at 85 x 85 mm before, 2 after: the clade-brackets demo, whose legend the marks send
 * left, and a domain line that runs on under a kept column).
 * <p>
 * Opened as aptx_render opens a tree (the legend column on), exported as the exporters lay out a page. Each page is
 * painted with the legends and with them in a sink (same placement, no ink): the pixels that differ are the legends'
 * ink, the ink of the second render is everything else.
 * <ul>
 * <li>filoviridae at 85 x 85 mm (6 pt labels; its column misses the limit by a point): the legend in the strip at its
 * ordinary size, the tree and the tree name above it, nothing covered;</li>
 * <li>color-by-rank-priority 85 mm wide, 85 to 115 mm tall: wherever its strip fits a third of the page only drawn
 * smaller, the legend at the LARGEST such size (a point larger does not fit) and no larger than the labels, its
 * swatches shrunk with it, its three genera in
 * columns (the labels' size follows the page's height since the rows rule, so the pages are swept);</li>
 * <li>nextstrain-ncov at 85 mm: its time axis and name stand above the strip;</li>
 * <li>node-data-links-none at 85 mm: names longer than the page cut to fit it; at 76 mm not even 6 pt fits a third
 * of the page -- the strip at 6 pt, up to half of it, the legend over nothing; at 85 x 40 mm not even half -- no
 * strip, the legend as it was;</li>
 * <li>node-data-links, labels at 6 pt, at page widths from 80 to 95 mm: somewhere a 6 pt legend whose swatches
 * shrink with it keeps its COLUMN (the fit tries the legend's own size first) -- no strip;</li>
 * <li>crowded-tracks with the domain legend at 120 x 100 mm: two legends in the strip, side by side; and every other
 * legend the strip can hold, each by its own route there: Size by (on a line below the Color-by legend), the pie
 * legend, the gene-family legend, the internal-taxonomy key;</li>
 * <li>clade-boxes-with-brackets from 180 x 130 down to 76 x 76 mm: the legend the clade marks send LEFT (no column is
 * kept for it) goes to the strip too -- one legend, its genus boxes' repeating one not drawn; coloured by family, two,
 * side by side; not on screen, not with the column off;</li>
 * <li>not on screen, and not with the column turned off.</li>
 * </ul>
 */
public final class LegendStripTest {

    private static final double SCALE = 2.0;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "LegendStrip: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        final boolean[] ok = { true };
        layoutOk( ok );
        if ( GraphicsEnvironment.isHeadless() ) {
            return ok[ 0 ];
        }
        try {
            withTree( "forester/demo/filoviridae-tree.xml", ok, ( mf, tp ) -> {
                final Page p = export( tp, 85, 85 );
                inStrip( ok, "filoviridae at 85 mm", p, 1 );
                if ( ( p.cap != 0f ) || ( p.geometry != 1.0 ) ) {
                    fail( ok, "filoviridae at 85 mm: the strip fits at the legend's ordinary size -- no cap, its own"
                            + " swatches (cap " + p.cap + ", geometry " + p.geometry + ")" );
                }
                if ( p.legend_pt != p.tip_pt ) {
                    fail( ok, "filoviridae at 85 mm: the legend at its ordinary size, the labels' " + p.tip_pt
                            + " pt, got " + p.legend_pt );
                }
                // NOT WITH THE COLUMN OFF: the user chose floating legends
                tp.setReserveLegendColumn( false );
                try {
                    final Page off = export( tp, 85, 85 );
                    if ( off.strip != 0 ) {
                        fail( ok, "with the legend column off there is no strip, got " + off.strip );
                    }
                    if ( off.legend_over_tree == 0 ) {
                        fail( ok, "fixture: with the column off the legend should float over the tree at 85 mm" );
                    }
                }
                finally {
                    tp.setReserveLegendColumn( true );
                }
            } );
            withTree( "forester/demo/color-by-rank-priority.xml", ok, ( mf, tp ) -> {
                // DRAWN SMALLER to fit a third of the page. Where on this tree's pages that happens depends on the
                // labels' size, which since the rows rule (fitLabelsToRows) follows the page's height too -- at
                // 85 x 85 mm the labels are 7 pt and the legend fits at their size -- so the pages are swept, 85 mm
                // wide and 85 to 115 tall, and the rule checked on every page that drew the legend smaller
                int capped = 0;
                for( int h_mm = 85; h_mm <= 115; h_mm += 5 ) {
                    final String at = "color-by-rank-priority at 85 x " + h_mm + " mm";
                    final Page p = export( tp, 85, h_mm );
                    inStrip( ok, at, p, 1 );
                    if ( p.cap <= 0f ) {
                        continue;
                    }
                    ++capped;
                    if ( ( p.legend_pt != p.cap ) || ( p.legend_pt > p.tip_pt ) ) {
                        fail( ok, at + ": the legend at its cap, no larger than the labels (labels " + p.tip_pt
                                + ", cap " + p.cap + ", legend " + p.legend_pt + ")" );
                    }
                    if ( !( p.geometry < 1.0 ) ) {
                        fail( ok, at + ": drawn smaller, the swatches shrink with the font, got " + p.geometry );
                    }
                    if ( p.strip > ( p.h / 3.0 ) ) {
                        fail( ok, at + ": the strip fits a third of the page, got " + p.strip + " of " + p.h );
                    }
                    // the largest size that fits: a point larger does not -- or, capped at the legends' own size
                    // (only the swatches shrink), the legends as they are, swatches their own, do not
                    if ( ( p.cap + 1f ) <= p.ordinary_pt ) {
                        if ( p.strip_one_size_up != -1 ) {
                            fail( ok, at + ": the largest size that fits -- a point larger, " + ( p.cap + 1f )
                                    + " pt, should not fit a third of the page, got a strip of " + p.strip_one_size_up );
                        }
                    }
                    else if ( p.strip_uncapped != -1 ) {
                        fail( ok, at + ": capped at the legends' own " + p.ordinary_pt + " pt, the legends as they are"
                                + " should not fit a third of the page, got a strip of " + p.strip_uncapped );
                    }
                    final Rectangle box = ( p.plan == null ) ? null : p.plan.get( "SHARED" );
                    if ( ( box == null ) || ( p.one_column == null ) || ( box.height >= p.one_column.height )
                            || ( box.width <= p.one_column.width ) ) {
                        fail( ok, at + ": the three genera spread over columns -- a box wider and shorter than the"
                                + " one-column legend (" + box + " vs " + p.one_column + ")" );
                    }
                }
                if ( capped == 0 ) {
                    fail( ok, "color-by-rank-priority: NOT EXERCISED -- no page from 85 x 85 to 85 x 115 mm drew its"
                            + " strip legend smaller" );
                }
                // NOT ON SCREEN: a window too narrow for the column keeps its legend where it was
                tp.calcParametersForPainting( 240, 600 );
                if ( tp.legendColumnReserve() != 0 ) {
                    fail( ok, "on screen: precondition: at 240 px the column is given up" );
                }
                if ( tp.legendStripHeightForTest() != 0 ) {
                    fail( ok, "on screen there is no strip, got " + tp.legendStripHeightForTest() );
                }
                mf.getMainPanel().getControlPanel().showWhole();
            } );
            withTree( "forester/demo/nextstrain-ncov.json", ok, ( mf, tp ) -> {
                // a time axis and a tree name, both pinned to the bottom of the page: they stand on the strip
                inStrip( ok, "nextstrain-ncov at 85 mm", export( tp, 85, 85 ), 1 );
            } );
            withTree( "forester/demo/node-data-links-none.xml", ok, ( mf, tp ) -> {
                final Page p = export( tp, 85, 85 );
                inStrip( ok, "node-data-links-none at 85 mm", p, 1 );
                final Rectangle box = ( p.plan == null ) ? null : p.plan.get( "SHARED" );
                if ( ( box == null ) || ( box.width > ( p.w - 20 ) ) ) {
                    fail( ok, "node-data-links-none at 85 mm: its long names cut to the page's width, got " + box );
                }
                // NOT EVEN 6 PT FITS A THIRD, at 76 mm: the strip may take up to half the page, at 6 pt, rather than
                // the legend lie over the tree (Christian, 2026-12-14, "strip up to half")
                final Page narrow = export( tp, 76.2, 76.2 );
                if ( narrow.strip <= ( narrow.h / 3.0 ) ) {
                    fail( ok, "node-data-links-none at 76 mm: fixture: its strip needs more than a third of the page, got "
                            + narrow.strip + " of " + narrow.h );
                }
                else {
                    if ( narrow.strip > ( narrow.h / 2.0 ) ) {
                        fail( ok, "node-data-links-none at 76 mm: the strip at most half the page, got " + narrow.strip
                                + " of " + narrow.h );
                    }
                    if ( narrow.legend_pt != TreePanel.autofitMinFontSizeStaticForTest() ) {
                        fail( ok, "node-data-links-none at 76 mm: past a third, the legend at the smallest size, got "
                                + narrow.legend_pt );
                    }
                    if ( narrow.legend_over_tree > 0 ) {
                        fail( ok, "node-data-links-none at 76 mm: the legend in the strip lies over nothing, got "
                                + narrow.legend_over_tree + " px" );
                    }
                }
                // TOO SHORT A PAGE: not even at 6 pt does the strip fit half of it
                final Page short_page = export( tp, 85, 40 );
                if ( short_page.column != 0 ) {
                    fail( ok, "node-data-links-none at 85 x 40 mm: precondition: no column, got " + short_page.column );
                }
                if ( short_page.strip != 0 ) {
                    fail( ok, "node-data-links-none at 85 x 40 mm: no strip -- not even at the floor does it fit"
                            + " half of the page -- got " + short_page.strip );
                }
                if ( ( short_page.cap != 0f ) || ( short_page.legend_pt < TreePanel.PROPERTY_LEGEND_MIN_FONT_SIZE ) ) {
                    fail( ok, "node-data-links-none at 85 x 40 mm: no strip -- the legend as it was, at its ordinary"
                            + " size (cap " + short_page.cap + ", " + short_page.legend_pt + " pt)" );
                }
            } );
            withTree( "forester/demo/node-data-links.xml", ok, ( mf, tp ) -> {
                // labels at 6 pt as the font-size control sets them -- the label fit alone lands on 6 pt here and on 7
                // on Linux and Windows (CI, 2026-12-13) -- so the legend's own size is the floor on every platform
                mf.getMainPanel().getTreeFontSet().setUserFontSize( 6 );
                mf.getMainPanel().getControlPanel().showWhole();
                // across page widths the column goes from refused to kept with full swatches; in between lies a band
                // where only the legend's own 6 pt with its swatches shrunk keeps it (a few mm wide, where exactly
                // depends on the platform's metrics)
                int reached = 0;
                for( int mm = 80; mm <= 95; ++mm ) {
                    final Page p = export( tp, mm, 85 );
                    if ( p.tip_pt != 6f ) {
                        fail( ok, "node-data-links at " + mm + " mm: precondition: 6 pt labels, got " + p.tip_pt );
                        return;
                    }
                    if ( ( p.column > 0 ) && ( p.cap != 0f ) ) {
                        if ( ( p.cap != 6f ) || ( p.legend_pt != 6f ) || !( p.geometry < 1.0 ) ) {
                            fail( ok, "node-data-links at " + mm + " mm: a column kept under a cap keeps it at the legend's"
                                    + " own 6 pt, its swatches shrunk (cap " + p.cap + ", " + p.legend_pt
                                    + " pt, geometry " + p.geometry + ")" );
                        }
                        if ( p.strip != 0 ) {
                            fail( ok, "node-data-links at " + mm + " mm: a kept column needs no strip, got " + p.strip );
                        }
                        ++reached;
                    }
                }
                if ( reached == 0 ) {
                    fail( ok, "node-data-links between 80 and 95 mm: at some width a 6 pt legend beside 6 pt labels keeps"
                            + " its column with its swatches shrunk -- none found" );
                }
            } );
            withTree( "forester/demo/crowded-tracks.xml", ok, ( mf, tp ) -> {
                final Options o = tp.getOptions();
                final Options.DOMAIN_LABEL_MODE was = o.getDomainLabelMode();
                o.setDomainLabelMode( Options.DOMAIN_LABEL_MODE.LEGEND );
                try {
                    final Page p = export( tp, 120, 100 );
                    inStrip( ok, "crowded-tracks with its domain legend at 120 x 100 mm", p, 2 );
                    final Rectangle a = ( p.plan == null ) ? null : p.plan.get( "SHARED" );
                    final Rectangle b = ( p.plan == null ) ? null : p.plan.get( "DOMAIN" );
                    if ( ( a == null ) || ( b == null ) || ( b.y != a.y ) || ( b.x < ( a.x + a.width + 10 ) ) ) {
                        fail( ok, "crowded-tracks at 120 x 100 mm: the Color-by and the domain legend side by side in"
                                + " the strip, the gap between them (" + p.plan + ")" );
                    }
                }
                finally {
                    o.setDomainLabelMode( was );
                }
            } );
            // LEGENDS THE CLADE MARKS SEND LEFT: no column is kept for them (the brackets hold the right edge), and at
            // their top-left corner they lay over the tree's first clades at every size -- in a fixed-size export they
            // go to the strip. Coloured by genus, as it opens, its genus boxes' legend only repeats the Color-by legend
            // and is not drawn (LegendRepeatTest): one legend, at every size down to a 76 mm column
            withTree( "forester/demo/clade-boxes-with-brackets.xml", ok, ( mf, tp ) -> {
                for( final double[] mm : new double[][] { { 180, 130 }, { 120, 100 }, { 85, 85 }, { 76.2, 76.2 } } ) {
                    final String at = "clade-boxes-with-brackets at " + mm[ 0 ] + " x " + mm[ 1 ] + " mm";
                    if ( !tp.legendDefaultGoesLeftForTest() ) {
                        fail( ok, at + ": precondition: the clade marks send the legend left" );
                    }
                    inStrip( ok, at, export( tp, mm[ 0 ], mm[ 1 ] ), 1, "SHARED" );
                }
                // coloured by FAMILY the two legends differ: both go to the strip, sharing a line, each in fewer columns
                tp.setColorByPropertyRef( "ncbi:family" );
                try {
                    for( final double[] mm : new double[][] { { 180, 130 }, { 120, 100 } } ) {
                        final String at = "clade-boxes-with-brackets coloured by family at " + mm[ 0 ] + " x " + mm[ 1 ]
                                + " mm";
                        final Page p = export( tp, mm[ 0 ], mm[ 1 ] );
                        inStrip( ok, at, p, 2 );
                        final Rectangle a = ( p.plan == null ) ? null : p.plan.get( "SHARED" );
                        final Rectangle b = ( p.plan == null ) ? null : p.plan.get( "RANK" );
                        if ( ( a == null ) || ( b == null ) || ( b.y != a.y ) || ( b.x < ( a.x + a.width + 10 ) ) ) {
                            fail( ok, at + ": the Color-by and the rank legend side by side, sharing a line (" + p.plan
                                    + ")" );
                        }
                    }
                }
                finally {
                    tp.setColorByPropertyRef( "ncbi:genus" );
                }
                // NOT WITH THE COLUMN OFF: the legends keep their corner, as on screen
                tp.setReserveLegendColumn( false );
                try {
                    final Page off = export( tp, 180, 130 );
                    if ( off.strip != 0 ) {
                        fail( ok, "clade-boxes-with-brackets, the legend column off: no strip, got " + off.strip );
                    }
                    if ( ( off.legend_ink == null ) || ( off.legend_ink.x > 12 ) || ( off.legend_ink.y > 12 ) ) {
                        fail( ok, "clade-boxes-with-brackets, the legend column off: the legends at the top left, got "
                                + off.legend_ink );
                    }
                }
                finally {
                    tp.setReserveLegendColumn( true );
                }
                // NOT ON SCREEN
                tp.calcParametersForPainting( 900, 700 );
                if ( tp.legendStripHeightForTest() != 0 ) {
                    fail( ok, "clade-boxes-with-brackets on screen: no strip, got " + tp.legendStripHeightForTest() );
                }
                mf.getMainPanel().getControlPanel().showWhole();
            } );
            // EVERY LEGEND THE STRIP CAN HOLD goes there (each has its own default spot to route): Size by -- below the
            // Color-by legend on a page too narrow for both side by side --, the pie legend holding the top right,
            // the gene-family legend and the internal-taxonomy key
            withTree( "forester/demo/color-by-property.xml", ok, ( mf, tp ) -> {
                tp.setSizeByPropertyRef( "data:year" );
                final Page p = export( tp, 45, 200 );
                inStrip( ok, "color-by-property sized by year at 45 x 200 mm", p, 2 );
                final Rectangle a = ( p.plan == null ) ? null : p.plan.get( "SHARED" );
                final Rectangle b = ( p.plan == null ) ? null : p.plan.get( "SIZE" );
                if ( ( a == null ) || ( b == null ) || ( b.x != 0 ) || ( b.y != ( a.y + a.height + 10 ) ) ) {
                    fail( ok, "color-by-property sized by year at 45 x 200 mm: the Size-by legend on a line of its own"
                            + " below the Color-by legend (" + p.plan + ")" );
                }
            } );
            withTree( "forester/demo/ancestral-pie-charts.xml", ok, ( mf, tp ) -> {
                tp.setColorByPropertyRef( null ); // the pie legend holds the top right only alone
                tp.setAncestralPieTrait( "location" );
                inStrip( ok, "ancestral-pie-charts (pies, no Color by) at 85 mm", export( tp, 85, 85 ), 1, "PIES" );
            } );
            withTree( "forester/demo/genome-regions.xml", ok, ( mf, tp ) -> {
                tp.setGeneLabelMode( GeneTrack.LabelMode.LEGEND );
                inStrip( ok, "genome-regions with its gene legend at 120 x 150 mm", export( tp, 120, 150 ), 1,
                         "GENE" );
            } );
            withTree( internalTaxa( false ), ok, ( mf, tp ) -> {
                final Options o = tp.getOptions();
                final boolean was = o.isShowInternalTaxonomyKey();
                o.setShowInternalTaxonomyKey( true );
                try {
                    inStrip( ok, "a tree with internal taxa, its key shown, at 85 mm", export( tp, 85, 85 ), 1,
                             "TAXA_KEY" );
                }
                finally {
                    o.setShowInternalTaxonomyKey( was );
                }
            } );
            // TWO LEGENDS SHARING A LINE, a name cut to its share: the key's long order row beside a Color-by legend
            withTree( internalTaxa( true ), ok, ( mf, tp ) -> {
                final Options o = tp.getOptions();
                final boolean was = o.isShowInternalTaxonomyKey();
                o.setShowInternalTaxonomyKey( true );
                try {
                    tp.setColorByPropertyRef( "data:host" );
                    final Page p = export( tp, 85, 85 );
                    inStrip( ok, "internal taxa coloured by host at 85 mm", p, 2, "TAXA_KEY" );
                    final Rectangle a = ( p.plan == null ) ? null : p.plan.get( "SHARED" );
                    final Rectangle b = ( p.plan == null ) ? null : p.plan.get( "TAXA_KEY" );
                    if ( ( a == null ) || ( b == null ) || ( b.y != a.y )
                            || ( ( a.width + b.width + 10 ) > ( p.w - 20 ) ) ) {
                        fail( ok, "internal taxa coloured by host at 85 mm: the Color-by legend and the key share a line,"
                                + " the key's rows cut to its share (" + p.plan + ")" );
                    }
                }
                finally {
                    o.setShowInternalTaxonomyKey( was );
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        return ok[ 0 ];
    }

    /** The strip's arithmetic, pure: the flow of boxes and the columns of a list legend. */
    private static void layoutOk( final boolean[] ok ) {
        final List<Rectangle> flow = TreePanel.flowStripBoxes( Arrays.asList( new Dimension( 100, 30 ),
                new Dimension( 100, 20 ), new Dimension( 50, 10 ) ), 221, 10 );
        if ( !Arrays.asList( new Rectangle( 0, 0, 100, 30 ), new Rectangle( 110, 0, 100, 20 ),
                new Rectangle( 0, 40, 50, 10 ) ).equals( flow ) ) {
            fail( ok, "flowStripBoxes: two on the first line, the third below the TALLER of them: " + flow );
        }
        final List<Rectangle> exact = TreePanel.flowStripBoxes( Arrays.asList( new Dimension( 100, 20 ),
                new Dimension( 111, 30 ) ), 221, 10 );
        if ( ( exact == null ) || ( exact.get( 1 ).x != 110 ) || ( exact.get( 1 ).y != 0 ) ) {
            fail( ok, "flowStripBoxes: a box ending exactly at the band's edge stays on the line: " + exact );
        }
        if ( TreePanel.flowStripBoxes( Arrays.asList( new Dimension( 50, 10 ), new Dimension( 222, 10 ) ), 221,
                                       10 ) != null ) {
            fail( ok, "flowStripBoxes: a box wider than the band: none" );
        }
        final int[] w = { 50, 40, 30, 20 };
        expectColumns( ok, "room 100", TreePanel.listLegendColumns( w, 100, 10 ), 50, 40 );
        expectColumns( ok, "room 99", TreePanel.listLegendColumns( w, 99, 10 ), 50 );
        expectColumns( ok, "room 170 (all four)", TreePanel.listLegendColumns( w, 170, 10 ), 50, 40, 30, 20 );
        expectColumns( ok, "room 0 (not in the strip)", TreePanel.listLegendColumns( w, 0, 10 ), 50 );
        expectColumns( ok, "one entry", TreePanel.listLegendColumns( new int[] { 70 }, 500, 10 ), 70 );
        expectColumns( ok, "row by row: column 0 holds entries 0 and 2",
                       TreePanel.listLegendColumns( new int[] { 10, 40, 60, 20 }, 120, 10 ), 60, 40 );
        expectColumns( ok, "planned columns", TreePanel.listLegendColumnsOf( new int[] { 10, 40, 60 }, 2 ), 60, 40 );
        expectColumns( ok, "planned columns past the entries",
                       TreePanel.listLegendColumnsOf( new int[] { 10, 40 }, 5 ), 10, 40 );
        if ( TreePanel.listLegendWidth( new int[] { 60, 40 }, 10 ) != 110 ) {
            fail( ok, "listLegendWidth: columns plus the gaps between them" );
        }
    }

    private static void expectColumns( final boolean[] ok, final String what, final int[] got,
                                       final int... expected ) {
        if ( !Arrays.equals( got, expected ) ) {
            fail( ok, "listLegendColumns, " + what + ": expected " + Arrays.toString( expected ) + ", got "
                    + Arrays.toString( got ) );
        }
    }

    /** The strip holds {@code legends} legends; every legend's ink lies in it, inside the page; the rest of the figure
     *  (tree, axis, name) above it; nothing covered. */
    private static void inStrip( final boolean[] ok, final String what, final Page p, final int legends ) {
        inStrip( ok, what, p, legends, null );
    }

    /** ...one of them {@code kind}. Every legend is drawn where its plan put it (the strip's legends start 10 pt in
     *  from the page's left edge and 10 pt below the strip's top). */
    private static void inStrip( final boolean[] ok, final String what, final Page p, final int legends,
                                 final String kind ) {
        if ( ( p.strip <= 0 ) || ( p.plan == null ) || ( p.plan.size() != legends )
                || ( ( kind != null ) && !p.plan.containsKey( kind ) ) ) {
            fail( ok, what + ": a strip with " + legends + " legend(s)" + ( ( kind != null ) ? ( ", " + kind ) : "" )
                    + ", got " + p.strip + " " + p.plan );
            return;
        }
        if ( p.column != 0 ) {
            fail( ok, what + ": precondition: the column given up, got " + p.column );
        }
        final int top = p.h - p.strip;
        if ( p.legend_ink == null ) {
            fail( ok, what + ": no legend ink" );
            return;
        }
        if ( p.legend_ink.y < top ) {
            fail( ok, what + ": the legend ink starts at " + p.legend_ink.y + " pt, above the strip's top " + top );
        }
        Rectangle planned = null;
        for( final Rectangle b : p.plan.values() ) {
            final Rectangle at = new Rectangle( b.x + 10, b.y + top + 10, b.width, b.height );
            planned = ( planned == null ) ? at : planned.union( at );
        }
        final Rectangle ink = p.legend_ink;
        if ( ( Math.abs( ink.x - planned.x ) > 1 ) || ( Math.abs( ink.y - planned.y ) > 1 )
                || ( Math.abs( ( ink.y + ink.height ) - ( planned.y + planned.height ) ) > 2 )
                || ( ( ink.x + ink.width ) > ( planned.x + planned.width + 3 ) ) ) {
            fail( ok, what + ": the legends drawn at " + ink + ", planned at " + planned );
        }
        if ( ( p.legend_ink.y + p.legend_ink.height ) > ( p.h - 5 ) ) {
            fail( ok, what + ": the legend ink runs to " + ( p.legend_ink.y + p.legend_ink.height )
                    + " pt, past the page's inset (" + p.h + " pt)" );
        }
        if ( ( p.legend_ink.x + p.legend_ink.width ) > ( p.w - 5 ) ) {
            fail( ok, what + ": the legend ink runs to x " + ( p.legend_ink.x + p.legend_ink.width )
                    + " pt, past the page's inset (" + p.w + " pt)" );
        }
        if ( p.figure_ink_bottom >= top ) {
            fail( ok, what + ": the figure's own ink reaches " + p.figure_ink_bottom + " pt, into the strip at " + top );
        }
        if ( p.legend_over_tree > 0 ) {
            fail( ok, what + ": the legend lies over the figure (" + p.legend_over_tree + " px)" );
        }
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    /** Opens {@code path} as aptx_render does (the legend column on), root-left, and runs {@code body} on the EDT. */
    private static void withTree( final String path, final boolean[] ok, final Body body ) throws Exception {
        withTree( FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ], ok, body );
    }

    /** Nine tips under six orders, one of them holding a family: an internal-taxonomy key of two ranks whose order
     *  row is longer than an 85 mm page is wide (it is cut to fit the strip); with {@code hosts} the tips carry a
     *  text field, data:host. */
    private static Phylogeny internalTaxa( final boolean hosts ) {
        final Phylogeny phy = new Phylogeny();
        phy.setRoot( node( node( taxon( "order", "Carnivora", taxon( "family", "Felidae", tip( "Felis catus" ),
                                                                      tip( "Panthera leo" ) ),
                                        tip( "Canis lupus" ) ),
                                 taxon( "order", "Rodentia", tip( "Mus musculus" ), tip( "Rattus norvegicus" ) ) ),
                           node( taxon( "order", "Primates", tip( "Homo sapiens" ) ),
                                 taxon( "order", "Chiroptera", tip( "Myotis lucifugus" ) ) ),
                           node( taxon( "order", "Lagomorpha", tip( "Oryctolagus cuniculus" ) ),
                                 taxon( "order", "Artiodactyla", tip( "Bos taurus" ) ) ) ) );
        phy.setRooted( true );
        if ( hosts ) { // and a field to colour the tips by: three hosts
            final String[] host = { "wild", "zoo", "farm" };
            int i = 0;
            for( final PhylogenyNode tip : phy.getExternalNodes() ) {
                final PropertiesList pl = new PropertiesList();
                pl.addProperty( new Property( "data:host", host[ i++ % host.length ], "", "xsd:string",
                                              Property.AppliesTo.NODE ) );
                tip.getNodeData().setProperties( pl );
            }
        }
        return phy;
    }

    private static PhylogenyNode tip( final String name ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        return n;
    }

    private static PhylogenyNode node( final PhylogenyNode... kids ) {
        final PhylogenyNode n = new PhylogenyNode();
        for( final PhylogenyNode k : kids ) {
            n.addAsChild( k );
        }
        return n;
    }

    private static PhylogenyNode taxon( final String rank, final String name, final PhylogenyNode... kids ) {
        final PhylogenyNode n = node( kids );
        final Taxonomy t = new Taxonomy();
        t.setScientificName( name );
        try {
            t.setRank( rank );
        }
        catch ( final Exception e ) {
            throw new RuntimeException( e );
        }
        n.getNodeData().setTaxonomy( t );
        return n;
    }

    private static void withTree( final Phylogeny phy, final boolean[] ok, final Body body ) throws Exception {
        final boolean was = MainFrame.isRenderingOnly();
        SwingUtilities.invokeAndWait( () -> {
            MainFrame mf = null;
            try {
                MainFrame.setRenderingOnly( true ); // no load-time dialogs
                mf = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
                // realized as FigureRenderer realizes it: labels are measured through a SHOWING panel's graphics
                mf._window.setLocation( -32000, -32000 );
                mf._window.setVisible( true );
                final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
                tp.setReserveLegendColumn( true );
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                mf.getMainPanel().getControlPanel().showWhole();
                body.run( mf, tp );
            }
            catch ( final Throwable t ) {
                t.printStackTrace();
                ok[ 0 ] = TestFail.here();
            }
            finally {
                MainFrame.setRenderingOnly( was );
                if ( mf != null ) {
                    mf.dispose();
                }
            }
        } );
    }

    private static final class Page {

        int                    w;
        int                    h;
        int                    column;
        int                    strip;
        Map<String, Rectangle> plan;
        Dimension              one_column;
        float                  cap;
        float                  legend_pt;
        float                  tip_pt;
        double                 geometry;
        int                    strip_one_size_up = -2; // the strip with the legends a point over the cap (-1: none fits)
        int                    strip_uncapped    = -2; // the strip at the legends' ordinary size, swatches their own
        float                  ordinary_pt;
        Rectangle              legend_ink;
        int                    figure_ink_bottom = -1;
        int                    legend_over_tree;
    }

    /** One fixed-size export laid out as the exporters lay it out; read while the export layout stands. */
    private static Page export( final TreePanel tp, final double w_mm, final double h_mm ) {
        final ExportSizeSpec spec = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, w_mm, h_mm, 300 );
        final Page p = new Page();
        p.w = spec.layoutWidthPt();
        p.h = spec.layoutHeightPt();
        final int[] token = tp.layoutForExportSize( p.w, p.h );
        try {
            p.column = tp.legendColumnReserve();
            p.strip = tp.legendStripHeightForTest();
            p.plan = tp.legendStripForTest();
            p.one_column = tp.sharedLegendSizeForTest();
            p.cap = tp.legendFontCapForTest();
            p.legend_pt = tp.legendFontSizeForTest();
            p.tip_pt = tp.getMainPanel().getTreeFontSet().getLargeFont().getSize2D();
            p.geometry = tp.legendGeometryScaleForTest();
            if ( p.cap > 0f ) {
                p.strip_one_size_up = tp.legendStripHeightAtForTest( p.cap + 1f );
                p.strip_uncapped = tp.legendStripHeightAtForTest( 0f );
                p.ordinary_pt = tp.legendOrdinaryFontSizeForTest();
            }
            final BufferedImage with = AptxUtil.renderPhylogenyToImage( p.w, p.h, tp, tp.getOptions(), false, SCALE,
                                                                        false );
            tp.paintLegendsForTest( false );
            final BufferedImage without;
            try {
                without = AptxUtil.renderPhylogenyToImage( p.w, p.h, tp, tp.getOptions(), false, SCALE, false );
            }
            finally {
                tp.paintLegendsForTest( true );
            }
            int x0 = Integer.MAX_VALUE, y0 = Integer.MAX_VALUE, x1 = -1, y1 = -1;
            for( int y = 0; y < with.getHeight(); ++y ) {
                for( int x = 0; x < with.getWidth(); ++x ) {
                    final int q = without.getRGB( x, y );
                    final boolean ink = isInk( q );
                    if ( ink ) {
                        p.figure_ink_bottom = Math.max( p.figure_ink_bottom, (int) ( y / SCALE ) );
                    }
                    if ( with.getRGB( x, y ) != q ) {
                        x0 = Math.min( x0, x );
                        y0 = Math.min( y0, y );
                        x1 = Math.max( x1, x );
                        y1 = Math.max( y1, y );
                        if ( ink ) {
                            ++p.legend_over_tree;
                        }
                    }
                }
            }
            if ( x1 >= 0 ) {
                p.legend_ink = new Rectangle( (int) ( x0 / SCALE ), (int) ( y0 / SCALE ),
                                              (int) Math.ceil( ( x1 - x0 + 1 ) / SCALE ),
                                              (int) Math.ceil( ( y1 - y0 + 1 ) / SCALE ) );
            }
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
        return p;
    }

    /** The core of a mark, not its antialiased fringe: a channel under 0xE8. */
    private static boolean isInk( final int p ) {
        return ( ( ( p >> 16 ) & 0xFF ) < 0xE8 ) || ( ( ( p >> 8 ) & 0xFF ) < 0xE8 ) || ( ( p & 0xFF ) < 0xE8 );
    }

    private static void fail( final boolean[] ok, final String message ) {
        System.out.println( "  [LegendStripTest] " + message );
        ok[ 0 ] = false;
    }
}
