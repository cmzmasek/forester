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
import java.util.Arrays;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;

/**
 * ROWS ({@code TreePanel.fitLabelsToRows}): in a fixed-size export of the rectangular family, tip labels the rows are
 * too close for are drawn smaller -- down to 6 pt -- rather than thinned by Auto-hide. The label fit answered the
 * width only: the animal tree of life at the default 180 x 130 mm hid 13 of its 25 tip labels at 12 pt.
 * <ul>
 * <li><b>every tip its label:</b> the animal tree of life root-left at 180 x 130 mm and the bat demo root-top at
 * 120 x 100 mm, each thinned at the size the width gave its labels: no label is thinned, at a smaller size;</li>
 * <li><b>no smaller than it must:</b> the size is the largest that does it -- chosen one size above (through the font
 * slider), the page comes back to it; and the page is the one a user who chose that size gets;</li>
 * <li><b>not for nothing:</b> a 600-tip tree on an 85 mm page, and the bat demo root-left at 120 x 100 mm (34 rows
 * under 7 pt apart), thinned even at 6 pt, keep the size the width gave their labels;</li>
 * <li><b>not the window:</b> a window too short for its rows keeps its labels' size and thins them as before.</li>
 * </ul>
 */
public final class ExportRowsFitTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "ExportRowsFit: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            withTree( ok, FigureRenderer.readTrees( new File( "forester/demo/animal-tree-of-life.xml" ) )[ 0 ],
                      ( mf, tp ) -> {
                          everyTip( ok, "animal tree of life root-left", mf, tp, "left", new double[] { 180, 130 } );
                          notTheWindow( ok, mf, tp );
                      } );
            withTree( ok, FigureRenderer.readTrees( new File( "forester/demo/bat-phylogeny.xml" ) )[ 0 ], ( mf, tp ) -> {
                everyTip( ok, "bat root-top", mf, tp, "top", new double[] { 120, 100 } );
                // root-left its 34 rows are under 7 pt apart on this page: thinned even at 6 pt, left as it was
                show( mf, tp, "left" );
                final int[] ceiling = new int[ 1 ];
                final int[] factor = new int[ 1 ];
                export( tp, new double[] { 120, 100 }, () -> {
                    ceiling[ 0 ] = tp.exportLabelCeilingForTest();
                    factor[ 0 ] = tp.dynamicHidingFactorForTest();
                } );
                if ( ( factor[ 0 ] <= 1 ) || ( ceiling[ 0 ] != Integer.MAX_VALUE ) ) {
                    fail( ok, "bat root-left 120 x 100 mm: thinned at any size (factor " + factor[ 0 ]
                            + "), the labels should keep the size the width gave them, got a cap of " + ceiling[ 0 ] );
                }
            } );
            final StringBuilder nh = new StringBuilder();
            nh.append( "(" );
            for( int i = 0; i < 600; ++i ) {
                nh.append( ( i > 0 ) ? "," : "" ).append( "t" ).append( i ).append( ":0.1" );
            }
            nh.append( ");" );
            withTree( ok, Phylogeny.createInstanceFromNhxString( nh.toString() ), ( mf, tp ) -> {
                notForNothing( ok, mf, tp );
            } );
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    private static void everyTip( final boolean[] ok, final String what, final MainFrame mf, final TreePanel tp,
                                  final String layout, final double[] mm ) {
        final String at = what + " " + (int) mm[ 0 ] + " x " + (int) mm[ 1 ] + " mm";
        show( mf, tp, layout );
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        final int user = fonts.getUserFontSize();
        // the fixture: at the user's size the rows ARE too close (the page thins the labels without the rule)
        final int[] at_user = new int[ 1 ];
        withRowsAt( tp, mm, user, () -> at_user[ 0 ] = tp.dynamicHidingFactorForTest() );
        final int[] settled = new int[ 1 ];
        final int[] factor = new int[ 1 ];
        final BufferedImage page = export( tp, mm, () -> {
            settled[ 0 ] = fonts.getLargeFont().getSize();
            factor[ 0 ] = tp.dynamicHidingFactorForTest();
        } );
        if ( factor[ 0 ] > 1 ) {
            fail( ok, at + ": the page thins its tip labels (every " + factor[ 0 ] + "th drawn) at " + settled[ 0 ]
                    + " pt" );
        }
        if ( settled[ 0 ] >= user ) {
            fail( ok, at + ": fixture: the labels should be drawn under the user's " + user + " pt, got " + settled[ 0 ] );
            return;
        }
        // no smaller than it must: one size above, chosen, comes back down to it
        final int one_above = settled[ 0 ] + (int) TreeFontSet.FONT_SIZE_CHANGE_STEP;
        final int[] got = new int[ 1 ];
        withUserFont( ok, at, cp, fonts, one_above, () -> export( tp, mm, () -> got[ 0 ] = fonts.getLargeFont().getSize() ) );
        if ( got[ 0 ] != settled[ 0 ] ) {
            fail( ok, at + ": from " + user + " pt the page settled at " + settled[ 0 ] + " pt, from " + one_above
                    + " pt at " + got[ 0 ] + " -- not the largest size that shows every label" );
        }
        // the page a user who chose that size gets
        final BufferedImage[] chosen = new BufferedImage[ 1 ];
        withUserFont( ok, at, cp, fonts, settled[ 0 ], () -> chosen[ 0 ] = export( tp, mm, () -> {
        } ) );
        if ( ( chosen[ 0 ] != null ) && !samePixels( page, chosen[ 0 ] ) ) {
            fail( ok, at + ": the page differs from the page with " + settled[ 0 ] + " pt chosen" );
        }
        if ( at_user[ 0 ] <= 1 ) {
            fail( ok, at + ": fixture: at the user's " + user + " pt the rows should be too close (factor "
                    + at_user[ 0 ] + ")" );
        }
    }

    /** Thinned even at 6 pt: the labels keep the size the width gave them. */
    private static void notForNothing( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final double[] mm = { 85, 85 };
        final int[] settled = new int[ 1 ];
        final int[] factor = new int[ 1 ];
        final int[] ceiling = new int[ 1 ];
        export( tp, mm, () -> {
            settled[ 0 ] = fonts.getLargeFont().getSize();
            factor[ 0 ] = tp.dynamicHidingFactorForTest();
            ceiling[ 0 ] = tp.exportLabelCeilingForTest();
        } );
        if ( factor[ 0 ] <= 1 ) {
            fail( ok, "600 tips at 85 mm: fixture: the rows are too close even for the labels the page draws" );
        }
        if ( ( ceiling[ 0 ] != Integer.MAX_VALUE ) || ( settled[ 0 ] != fonts.getUserFontSize() ) ) {
            fail( ok, "600 tips at 85 mm: thinned at any size, the labels should keep the user's " + fonts.getUserFontSize()
                    + " pt (short names, nothing for the width to shrink), got " + settled[ 0 ] + " pt, a cap of "
                    + ceiling[ 0 ] );
        }
    }

    /** The window's rows do not size its labels. */
    private static void notTheWindow( final boolean[] ok, final MainFrame mf, final TreePanel tp ) {
        show( mf, tp, "left" );
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        tp.setSize( 900, 180 );
        fonts.setUserFontSize( fonts.getUserFontSize() );
        tp.calcParametersForPainting( 900, 180 );
        if ( tp.dynamicHidingFactorForTest() <= 1 ) {
            fail( ok, "fixture: a window 180 px tall is too short for the animal tree's rows" );
        }
        if ( fonts.getLargeFont().getSize() != fonts.getUserFontSize() ) {
            fail( ok, "a window too short for its rows keeps its labels' size, got " + fonts.getLargeFont().getSize()
                    + " pt of " + fonts.getUserFontSize() );
        }
        if ( tp.exportLabelCeilingForTest() != Integer.MAX_VALUE ) {
            fail( ok, "after an export the window has no cap on its labels, got " + tp.exportLabelCeilingForTest() );
        }
        mf.getMainPanel().getControlPanel().showWhole();
    }

    /** The rows' thinning at {@code size} with the rule out of the way: the panel laid out at the page's size as a
     *  window is (no export, so no cap), from that size. */
    private static void withRowsAt( final TreePanel tp, final double[] mm, final int size, final Runnable body ) {
        final ExportSizeSpec s = spec( mm );
        final TreeFontSet fonts = tp.getMainPanel().getTreeFontSet();
        final int w0 = tp.getWidth();
        final int h0 = tp.getHeight();
        final int user = fonts.getUserFontSize();
        try {
            tp.setSize( s.layoutWidthPt(), s.layoutHeightPt() );
            fonts.setUserFontSize( size );
            tp.calcParametersForPainting( s.layoutWidthPt(), s.layoutHeightPt() );
            body.run();
        }
        finally {
            fonts.setUserFontSize( user );
            tp.setSize( w0, h0 );
            tp.calcParametersForPainting( w0, h0 );
        }
    }

    private static BufferedImage export( final TreePanel tp, final double[] mm, final Runnable during ) {
        final ExportSizeSpec s = spec( mm );
        final int[] token = tp.layoutForExportSize( s.layoutWidthPt(), s.layoutHeightPt() );
        try {
            during.run();
            return AptxUtil.renderPhylogenyToImage( s.layoutWidthPt(), s.layoutHeightPt(), tp, tp.getOptions(), false,
                                                    1.0, false );
        }
        finally {
            tp.restoreLayoutAfterExport( token );
        }
    }

    private static void withUserFont( final boolean[] ok, final String at, final ControlPanel cp,
                                      final TreeFontSet fonts, final int size, final Runnable body ) {
        final int user = fonts.getUserFontSize();
        setSlider( cp, size );
        try {
            if ( fonts.getUserFontSize() != size ) {
                fail( ok, at + ": fixture: the font slider set " + fonts.getUserFontSize() + " pt, not " + size );
                return;
            }
            body.run();
        }
        finally {
            setSlider( cp, user );
        }
    }

    private static void setSlider( final ControlPanel cp, final int size ) {
        if ( cp.getFontSizeSliderValue() == size ) {
            cp.setFontSizeSliderValue( size + 1 );
        }
        cp.setFontSizeSliderValue( size );
    }

    private static boolean samePixels( final BufferedImage a, final BufferedImage b ) {
        if ( ( a.getWidth() != b.getWidth() ) || ( a.getHeight() != b.getHeight() ) ) {
            return false;
        }
        return Arrays.equals( a.getRGB( 0, 0, a.getWidth(), a.getHeight(), null, 0, a.getWidth() ),
                              b.getRGB( 0, 0, b.getWidth(), b.getHeight(), null, 0, b.getWidth() ) );
    }

    private static ExportSizeSpec spec( final double[] mm ) {
        return new ExportSizeSpec( ExportSizeSpec.Unit.MILLIMETERS, mm[ 0 ], mm[ 1 ], 300 );
    }

    private static void show( final MainFrame mf, final TreePanel tp, final String layout ) {
        mf.typeChanged( mf._rectangular_type_cbmi );
        tp.setTreeOrientation( layout.equals( "top" ) ? Options.TREE_ORIENTATION.ROOT_TOP
                : Options.TREE_ORIENTATION.ROOT_LEFT );
        mf.getMainPanel().getControlPanel().showWhole();
    }

    private interface Body {

        void run( MainFrame mf, TreePanel tp ) throws Exception;
    }

    private static void withTree( final boolean[] ok, final Phylogeny phy, final Body body ) throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                                   "export rows fit" );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    tp.setReserveLegendColumn( true );
                    body.run( mf[ 0 ], tp );
                }
                catch ( final Throwable t ) {
                    fail( ok, "unexpected: " + t );
                    t.printStackTrace();
                }
            } );
        }
        finally {
            if ( mf[ 0 ] != null ) {
                SwingUtilities.invokeAndWait( () -> mf[ 0 ].dispose() );
            }
        }
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [ExportRowsFitTest] " + message );
    }
}
