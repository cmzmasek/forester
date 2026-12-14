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
 * The domain track on a fixed-size page ({@code TreePanel.effectiveDomainStructureWidth}, the kept label cut in
 * {@code calcParametersForPainting}; Christian, 2026-12-14, "cap + cut names"): the track's width is the user's, in
 * the WINDOW's pixels -- on an 85 mm page a track set for a 900 px window ran past the labels' room, under the legend
 * column and off the page. In an export it takes at most a quarter of the page along the depth, and where the labels
 * and the track still overflow their room the names are cut (on a page there is no scroll bar for the overflow).
 * <ul>
 * <li><b>a quarter of the page:</b> the domain-architectures demo root-left at 85 x 85 mm and root-top at 120 x 85 mm
 * (the depth runs down the shorter side): the domains' ink spans no more than a quarter of the page's depth -- where
 * the user's track is wider than that;</li>
 * <li><b>nothing under the legend, nothing off the page:</b> the node-data-links demo at 85 x 85 mm keeps its legend
 * column, and no domain ink lies in it or past the page's edge;</li>
 * <li><b>not the window:</b> the window draws the user's width.</li>
 * </ul>
 * The domains' ink is found as a difference: the page laid out with them, painted with and without them.
 */
public final class ExportDomainTrackTest {

    private static final double SCALE = 2.0;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "ExportDomainTrack: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            withTree( ok, "forester/demo/domain-architectures.xml", ( mf, tp ) -> {
                for( final boolean top : new boolean[] { false, true } ) {
                    show( mf, tp, top );
                    // root-top on a page wider than tall: the depth is the page's HEIGHT there, the smaller side
                    final double[] mm = top ? new double[] { 120, 85 } : new double[] { 85, 85 };
                    final String at = "domain-architectures " + ( top ? "root-top" : "root-left" ) + " " + (int) mm[ 0 ]
                            + " x " + (int) mm[ 1 ] + " mm";
                    final ExportSizeSpec s = spec( mm );
                    final double depth = top ? s.layoutHeightPt() : s.layoutWidthPt();
                    if ( tp.domainStructureWidthForTest() <= ( 0.25 * depth ) ) {
                        fail( ok, at + ": fixture: the user's track (" + tp.domainStructureWidthForTest()
                                + ") is wider than a quarter of the page's depth (" + depth + ")" );
                        continue;
                    }
                    final int[] ink = domainInk( tp, mm );
                    if ( ink == null ) {
                        fail( ok, at + ": fixture: the page draws domains" );
                        continue;
                    }
                    final double extent = ( top ? ( ink[ 3 ] - ink[ 1 ] ) : ( ink[ 2 ] - ink[ 0 ] ) ) / SCALE;
                    if ( extent > ( ( 0.25 * depth ) + 1 ) ) {
                        fail( ok, at + ": the domains span " + extent + " pt of the page's " + depth
                                + " -- more than a quarter" );
                    }
                }
                // not the window: widened past a quarter of the window (as d+ does), the window draws all of it
                show( mf, tp, false );
                for( int i = 0; ( i < 12 ) && ( tp.domainStructureWidthForTest() <= ( 0.3 * tp.getWidth() ) ); ++i ) {
                    tp.zoomInDomainStructure();
                }
                tp.calcParametersForPainting( tp.getWidth(), tp.getHeight() );
                if ( tp.domainStructureWidthForTest() <= ( 0.3 * tp.getWidth() ) ) {
                    fail( ok, "fixture: the track widened past a quarter of the window, got " + tp.domainStructureWidthForTest()
                            + " of " + tp.getWidth() );
                }
                else if ( tp.effectiveDomainStructureWidthForTest() != tp.domainStructureWidthForTest() ) {
                    fail( ok, "the window draws the user's track, " + tp.domainStructureWidthForTest() + ", got "
                            + tp.effectiveDomainStructureWidthForTest() );
                }
            } );
            withTree( ok, "forester/demo/node-data-links.xml", ( mf, tp ) -> {
                show( mf, tp, false );
                final double[] mm = { 85, 85 };
                final ExportSizeSpec s = spec( mm );
                final int[] column = new int[ 1 ];
                final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
                try {
                    column[ 0 ] = tp.legendColumnReserve();
                }
                finally {
                    tp.restoreLayoutAfterExport( token );
                }
                final int[] ink = domainInk( tp, mm );
                if ( ( column[ 0 ] <= 0 ) || ( ink == null ) ) {
                    fail( ok, "node-data-links 85 x 85 mm: fixture: a legend column (" + column[ 0 ]
                            + ") and domains drawn (" + ( ink != null ) + ")" );
                    return;
                }
                final double right = ink[ 2 ] / SCALE;
                final double limit = s.layoutWidthPt() - column[ 0 ];
                if ( right > ( limit + 1 ) ) {
                    fail( ok, "node-data-links 85 x 85 mm: the domains reach x = " + right + ", into the legend column"
                            + " that starts at " + limit + " (the page is " + s.layoutWidthPt() + " wide)" );
                }
            } );
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    /** The bounds {x0, y0, x1, y1} (image pixels) of the domains' ink on the page, or null where there is none: the
     *  page with and without its domains, one layout. */
    private static int[] domainInk( final TreePanel tp, final double[] mm ) {
        final ExportSizeSpec s = spec( mm );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        try {
            final BufferedImage with = AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp,
                                                                        tp.getOptions(), false, SCALE, false );
            tp.paintDomainsForTest( false );
            final BufferedImage without;
            try {
                without = AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(),
                                                           false, SCALE, false );
            }
            finally {
                tp.paintDomainsForTest( true );
            }
            int x0 = Integer.MAX_VALUE, y0 = Integer.MAX_VALUE, x1 = -1, y1 = -1;
            for( int y = 0; y < with.getHeight(); ++y ) {
                for( int x = 0; x < with.getWidth(); ++x ) {
                    if ( with.getRGB( x, y ) != without.getRGB( x, y ) ) {
                        x0 = Math.min( x0, x );
                        y0 = Math.min( y0, y );
                        x1 = Math.max( x1, x );
                        y1 = Math.max( y1, y );
                    }
                }
            }
            return ( x1 < 0 ) ? null : new int[] { x0, y0, x1, y1 };
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
    }

    private static ExportSizeSpec spec( final double[] mm ) {
        return new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, mm[ 0 ], mm[ 1 ], 300 );
    }

    private static void show( final MainFrame mf, final TreePanel tp, final boolean top ) {
        mf.typeChanged( mf._rectangular_type_cbmi );
        tp.setTreeOrientation( top ? Options.TREE_ORIENTATION.ROOT_TOP : Options.TREE_ORIENTATION.ROOT_LEFT );
        mf.getMainPanel().getControlPanel().showWhole();
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    /** Opens {@code path} as aptx_render does (the legend column on), in the program's own window. */
    private static void withTree( final boolean[] ok, final String path, final Body body ) throws Exception {
        final Phylogeny phy = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), path ) )[ 0 ];
        final boolean was = MainFrame.isRenderingOnly();
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    MainFrame.setRenderingOnly( true );
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration() );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    mf[ 0 ]._window.setVisible( true );
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setReserveLegendColumn( true );
                    body.run( mf[ 0 ], tp );
                }
                catch ( final Throwable t ) {
                    fail( ok, path + ": unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        finally {
            if ( mf[ 0 ] != null ) {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            }
            MainFrame.setRenderingOnly( was );
        }
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [ExportDomainTrackTest] " + message );
    }
}
