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

import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.io.File;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * The legend on a SMALL page ({@code TreePanel.fitLegendFontToColumn}, {@code legendGeometryScale}): in a fixed-size
 * export of a rectangular root-left tree, a right-edge legend too wide for its column at its ordinary size gets the
 * size that keeps the column, its swatch and padding shrinking with it, and the labels fit beside it -- instead of the
 * column being given up and the legend lying over the tree (on the demo trees with a legend: 41 of 42 at 85 x 85 mm
 * before, 12 after; most of the rest then go to the strip below the tree, {@link LegendStripTest}).
 * <p>
 * Opened as aptx_render opens a tree (the legend column on), exported as the exporters lay out a page. Whether the
 * legend lies over the tree is measured as the paint sees it: each page is painted with the legends and with them in
 * a sink (same placement, no ink); tree ink the legends changed is ink they cover.
 * <ul>
 * <li>the colour-by-host demo at 85 x 85 mm: the column is kept, at a smaller legend font than the default page
 * gives it (the labels' size, at which the column holds), and the legend covers nothing -- where a floating legend
 * (the column off) covers the tree;</li>
 * <li>the gene-duplication demo at 85 x 85 mm: a legend that fits only with its swatch and padding shrunk with its
 * font; at the default size its 10 pt legend (the labels' size, nobody shrank it) keeps its look;</li>
 * <li>a legend too wide even at the floor (the node-data-links demo's long names at 85 x 85 mm): the column is given
 * up, and the legend is not over the tree (it goes below it, {@link LegendStripTest});</li>
 * <li>not on screen: a window too narrow for the column keeps the legend's size.</li>
 * </ul>
 */
public final class LegendSmallPageTest {

    private static final double SCALE = 2.0;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "LegendSmallPage: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            withTree( "forester/demo/color-by-property.xml", ok, ( mf, tp ) -> {
                final Page def = export( tp, 180, 130 );
                final Page small = export( tp, 85, 85 );
                if ( def.cap != 0f ) {
                    fail( ok, "color-by-property at the default size: the legend fits its column as it is, no cap, got "
                            + def.cap );
                }
                // smaller than at the default size, whichever way it gets there: since the export judges the column at
                // every size the label fit tries (ExportStartStateTest), the legend here is drawn at the labels' 6 pt
                // and keeps its column at that size uncapped; the capped legend is gene-duplication's, below
                if ( small.legend_pt >= def.legend_pt ) {
                    fail( ok, "color-by-property at 85 mm: the legend should be drawn smaller to keep its column (legend "
                            + small.legend_pt + " pt, " + def.legend_pt + " pt at the default; cap " + small.cap + ")" );
                }
                if ( small.column <= 0 ) {
                    fail( ok, "color-by-property at 85 mm: the legend should keep its column" );
                }
                if ( small.legend_over_tree > 0 ) {
                    fail( ok, "color-by-property at 85 mm: the legend lies over the tree (" + small.legend_over_tree
                            + " px)" );
                }
                // the fixture needs it: without the column the legend floats over the tree on this page
                tp.setReserveLegendColumn( false );
                try {
                    final Page floating = export( tp, 85, 85 );
                    if ( floating.legend_over_tree == 0 ) {
                        fail( ok, "fixture: at 85 mm a floating legend should lie over the tree" );
                    }
                    if ( floating.cap != 0f ) {
                        fail( ok, "with no legend column there is nothing to keep: no cap, got " + floating.cap );
                    }
                }
                finally {
                    tp.setReserveLegendColumn( true );
                }
                // NOT ON SCREEN: a layout for the window, too narrow for the column, keeps the legend's size
                tp.calcParametersForPainting( 240, 600 );
                if ( tp.legendColumnReserve() != 0 ) {
                    fail( ok, "on screen: precondition: at 240 px the column is given up" );
                }
                if ( tp.legendFontCapForTest() != 0f ) {
                    fail( ok, "on screen the legend keeps its size, got a cap of " + tp.legendFontCapForTest() );
                }
                mf.getMainPanel().getControlPanel().showWhole();
            } );
            withTree( "forester/demo/gene-duplication.xml", ok, ( mf, tp ) -> {
                final Page def = export( tp, 180, 130 );
                if ( ( def.cap != 0f ) || ( def.legend_pt >= PROPERTY_LEGEND_MIN() ) ) {
                    fail( ok, "gene-duplication at the default size: precondition: a legend under 11 pt nobody capped (cap "
                            + def.cap + ", " + def.legend_pt + " pt)" );
                }
                if ( def.geometry != 1.0 ) {
                    fail( ok, "gene-duplication at the default size: a legend nobody shrank keeps its swatch and padding,"
                            + " got a scale of " + def.geometry );
                }
                final Page small = export( tp, 85, 85 );
                if ( ( small.column <= 0 ) || ( small.legend_over_tree > 0 ) ) {
                    fail( ok, "gene-duplication at 85 mm: the legend should keep its column and cover nothing (column "
                            + small.column + ", " + small.legend_over_tree + " px over the tree)" );
                }
                if ( !( small.geometry < 1.0 ) ) {
                    fail( ok, "gene-duplication at 85 mm: the swatch and padding shrink with the legend's font, got "
                            + small.geometry );
                }
            } );
            withTree( "forester/demo/node-data-links-none.xml", ok, ( mf, tp ) -> {
                final Page small = export( tp, 85, 85 );
                if ( small.column != 0 ) {
                    fail( ok, "node-data-links-none at 85 mm: precondition: too wide for any column, got " + small.column );
                }
                // not even at the floor: the column is given up -- and the legend goes below the tree
                // (LegendStripTest; where not even the strip fits, it keeps its ordinary size there too)
                if ( small.legend_over_tree > 0 ) {
                    fail( ok, "node-data-links-none at 85 mm: no column, and the legend below the tree, not over it ("
                            + small.legend_over_tree + " px)" );
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
        return ok[ 0 ];
    }

    private static float PROPERTY_LEGEND_MIN() {
        return TreePanel.PROPERTY_LEGEND_MIN_FONT_SIZE;
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    /** Opens {@code path} as aptx_render does (the legend column on), root-left, and runs {@code body} on the EDT. */
    private static void withTree( final String path, final boolean[] ok, final Body body ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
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

        int    column;
        float  cap;
        float  legend_pt;
        double geometry;
        int    legend_over_tree;
    }

    /** One fixed-size export laid out as the exporters lay it out; read while the export layout stands. */
    private static Page export( final TreePanel tp, final double w_mm, final double h_mm ) {
        final ExportSizeSpec spec = new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, w_mm, h_mm, 300 );
        final int w = spec.layoutWidthPt();
        final int h = spec.layoutHeightPt();
        final Page p = new Page();
        final int[] token = tp.layoutForExportSize( w, h );
        try {
            p.column = tp.legendColumnReserve();
            p.cap = tp.legendFontCapForTest();
            p.legend_pt = tp.legendFontSizeForTest();
            p.geometry = tp.legendGeometryScaleForTest();
            final BufferedImage with = AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, SCALE, false );
            tp.paintLegendsForTest( false );
            final BufferedImage without;
            try {
                without = AptxUtil.renderPhylogenyToImage( w, h, tp, tp.getOptions(), false, SCALE, false );
            }
            finally {
                tp.paintLegendsForTest( true );
            }
            for( int y = 0; y < with.getHeight(); ++y ) {
                for( int x = 0; x < with.getWidth(); ++x ) {
                    if ( ( with.getRGB( x, y ) != without.getRGB( x, y ) ) && isInk( without.getRGB( x, y ) ) ) {
                        ++p.legend_over_tree;
                    }
                }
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
        System.out.println( "  [LegendSmallPageTest] " + message );
        ok[ 0 ] = false;
    }
}
