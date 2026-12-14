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
import java.io.File;
import java.nio.file.Files;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * The WINDOW's tip-label fit ({@code TreePanel.fitTipLabelFont}), judged at every size it tries. Until 2026-12-14 it
 * judged the labels' room at the size it started from, and where that room depends on the size -- an annotation
 * column is as wide as the labels are tall, clade bands carry names -- the window flipped between two sizes on
 * consecutive layouts (the clustergram at 550 px: 8, 12, 8 pt; clade-boxes at 300 px: 6, 8, 7).
 * <ul>
 * <li><b>it settles:</b> laid out three times at one size, the window keeps the size the first layout chose -- in all
 * five layouts, at widths from 300 to 1400 px, two heights; and narrowed from 1400 to 400 px and widened back, it
 * ends where it started; and those fixtures DO make the room depend on the size (the old fit flipped on them);</li>
 * <li><b>it fits:</b> the labels the window settles on fit the room measured at that size, unless at the smallest
 * size;</li>
 * <li><b>no smaller than it must:</b> where the window shrank the labels from the user's size to F, the user choosing
 * F + 1 gets F again: F + 1 does not fit;</li>
 * <li><b>the cost:</b> growing is checked on an estimate before the labels are measured at the next size, so a
 * window laid out again at the same size, its labels shrunk, measures them once in most layouts (every layout
 * measured them three times without it: 111 to 206 ms on a 250,000-tip tree);</li>
 * <li><b>the safety net:</b> with the estimate made to say every next size fits, the measurement after it still
 * keeps the window settled, and a layout that shrinks measures the labels once per size it passes through.</li>
 * </ul>
 * Fixtures: the clustergram (the sparse-accessory-genome demo and its table, View &gt; Clustergram), the clade-boxes
 * and clade-boxes-crowded demos.
 */
public final class WindowLabelFitTest {

    private static final String[] LAYOUTS = { "root-left", "root-top", "root-bottom", "circular", "unrooted" };
    private static final int[]    HEIGHTS = { 500, 800 };
    private static final int[]    DRAG    = { 1400, 1000, 700, 400, 700, 1000, 1400 };

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "WindowLabelFit: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        try {
            final Phylogeny cg = FigureRenderer.readTrees( new File( "forester/demo/sparse-accessory-genome.xml" ) )[ 0 ];
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( Files
                    .readString( new File( "forester/demo/sparse-accessory-genome.tsv" ).toPath() ) );
            NodeDataImporter.apply( cg, table, table.defaultKeyColumn(), NodeDataImporter.MatchBy.TIP_NAME );
            // (guarded: View > Clustergram on a tree without fields opens a message box)
            int with_data = 0;
            for( final PhylogenyNode t : cg.getExternalNodes() ) {
                if ( ( t.getNodeData().getProperties() != null ) && ( t.getNodeData().getProperties().size() > 0 ) ) {
                    ++with_data;
                }
            }
            if ( with_data != cg.getNumberOfExternalNodes() ) {
                fail( ok, "fixture: the table reaches every tip of the clustergram demo, got " + with_data );
            }
            else {
                fixture( ok, "clustergram", cg, true );
            }
            fixture( ok, "clade-boxes", FigureRenderer.readTrees( new File( "forester/demo/clade-boxes.xml" ) )[ 0 ],
                     false );
            fixture( ok, "clade-boxes-crowded",
                     FigureRenderer.readTrees( new File( "forester/demo/clade-boxes-crowded.xml" ) )[ 0 ], false );
        }
        catch ( final Throwable t ) {
            fail( ok, "unexpected: " + t );
            t.printStackTrace();
        }
        return ok[ 0 ];
    }

    private static void fixture( final boolean[] ok, final String name, final Phylogeny phy, final boolean clustergram )
            throws Exception {
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            SwingUtilities.invokeAndWait( () -> {
                try {
                    mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, new Configuration(),
                                                                   "window label fit" );
                    mf[ 0 ]._window.setLocation( -32000, -32000 );
                    final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
                    if ( clustergram ) {
                        mf[ 0 ].applyClustergramPreset();
                        if ( tp.annotationColumnCountForTest() != 18 ) {
                            fail( ok, "fixture: View > Clustergram on the demo shows 18 columns, got "
                                    + tp.annotationColumnCountForTest() );
                            return;
                        }
                    }
                    run( ok, name, mf[ 0 ], tp );
                    safetyNet( ok, name, mf[ 0 ], tp );
                }
                catch ( final Throwable t ) {
                    fail( ok, name + ": unexpected: " + t );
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

    private static void run( final boolean[] ok, final String name, final MainFrame mf, final TreePanel tp ) {
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        final int user = fonts.getUserFontSize();
        final int min = tp.autofitMinFontSizeForTest();
        int shrunk = 0; // windows that shrank the labels (the checks below have something to look at)
        int repeated = 0; // layouts again at a size, the labels shrunk ...
        int remeasured = 0; // ... that measured them more than once
        int room_depends = 0; // windows where the room at the settled size differs from the room at the user's
        for( final String layout : LAYOUTS ) {
            show( mf, tp, layout );
            final boolean vertical = layout.startsWith( "root-t" ) || layout.startsWith( "root-b" );
            for( final int h : HEIGHTS ) {
                for( int w = 300; w <= 1400; w += 50 ) {
                    final String at = name + " " + layout + " " + w + " x " + h;
                    tp.setSize( w, h );
                    fonts.setUserFontSize( user );
                    tp.calcParametersForPainting( w, h );
                    final int first = fonts.getLargeFont().getSize();
                    final long before = tp.labelMeasuresForTest();
                    tp.calcParametersForPainting( w, h );
                    final long measures = tp.labelMeasuresForTest() - before;
                    final int second = fonts.getLargeFont().getSize();
                    tp.calcParametersForPainting( w, h );
                    final int third = fonts.getLargeFont().getSize();
                    // ---- it settles ----
                    if ( ( second != first ) || ( third != first ) ) {
                        fail( ok, at + ": laid out three times, the labels went " + first + ", " + second + ", " + third
                                + " pt" );
                        continue;
                    }
                    if ( first >= user ) {
                        continue;
                    }
                    ++shrunk;
                    ++repeated;
                    if ( measures > 1 ) {
                        ++remeasured;
                    }
                    // ---- it fits (the rectangular layouts: the radial ones trade the radius, not a column) ----
                    final int room_x = vertical ? h : w;
                    if ( !layout.equals( "circular" ) && !layout.equals( "unrooted" ) ) {
                        final int room = tp.labelRoomForTest( room_x );
                        if ( ( tp.getLongestExtNodeInfo() > room ) && ( first > min ) ) {
                            fail( ok, at + ": settled at " + first + " pt, the labels (" + tp.getLongestExtNodeInfo()
                                    + " px) overflow their room there (" + room + " px)" );
                        }
                        fonts.setUserFontSize( user );
                        if ( tp.labelRoomForTest( room_x ) != room ) {
                            ++room_depends;
                        }
                        fonts.setUserFontSize( user );
                        tp.calcParametersForPainting( w, h ); // back to the settled layout
                    }
                    // ---- no smaller than it must: the user choosing one size more gets the same ----
                    final int one_above = first + (int) TreeFontSet.FONT_SIZE_CHANGE_STEP;
                    setSlider( cp, one_above );
                    try {
                        if ( fonts.getUserFontSize() != one_above ) {
                            fail( ok, at + ": fixture: the font slider set " + fonts.getUserFontSize() + ", not "
                                    + one_above );
                        }
                        else {
                            tp.calcParametersForPainting( w, h );
                            if ( fonts.getLargeFont().getSize() != first ) {
                                fail( ok, at + ": from " + user + " pt the window settled at " + first + " pt, from "
                                        + one_above + " pt at " + fonts.getLargeFont().getSize() + " -- " + first
                                        + " pt is not the largest size that fits" );
                            }
                        }
                    }
                    finally {
                        setSlider( cp, user );
                    }
                }
                // ---- narrowed and widened back, it ends where it started ----
                fonts.setUserFontSize( user );
                final StringBuilder seq = new StringBuilder();
                int start = -1;
                int end = -1;
                for( final int w : DRAG ) {
                    tp.setSize( w, h );
                    tp.calcParametersForPainting( w, h );
                    final int size = fonts.getLargeFont().getSize();
                    seq.append( ' ' ).append( w ).append( ':' ).append( size );
                    if ( start < 0 ) {
                        start = size;
                    }
                    end = size;
                }
                if ( end != start ) {
                    fail( ok, name + " " + layout + " height " + h + ": narrowed and widened back, the labels went"
                            + seq );
                }
            }
        }
        if ( shrunk == 0 ) {
            fail( ok, name + ": NOT EXERCISED -- no window shrank the labels" );
        }
        if ( room_depends == 0 ) {
            fail( ok, name + ": NOT EXERCISED -- the labels' room never depended on their size" );
        }
        if ( ( repeated > 0 ) && ( ( 2 * remeasured ) > repeated ) ) {
            fail( ok, name + ": laid out again at the same size, " + remeasured + " of " + repeated
                    + " windows measured the labels more than once -- the grow check is not estimating first" );
        }
        System.out.println( "  [WindowLabelFitTest] " + name + ": " + shrunk + " windows shrank the labels, the room "
                + "depended on the size in " + room_depends + ", " + remeasured + " of " + repeated
                + " re-layouts measured the labels more than once" );
    }

    /**
     * The estimate wrong on purpose ({@code TreePanel.growEstimateAlwaysFitsForTest}: it says every next size fits):
     * the labels measured at that size, and the step back where they do not fit, still keep the window from growing
     * into a size it would shrink from on the next layout; and a layout that shrinks the labels measures them once at
     * the start and once per size it passes through, no more -- it does not try the size above, which it has just
     * left because it did not fit.
     */
    private static void safetyNet( final boolean[] ok, final String name, final MainFrame mf, final TreePanel tp ) {
        final TreeFontSet fonts = mf.getMainPanel().getTreeFontSet();
        final int user = fonts.getUserFontSize();
        final int min = tp.autofitMinFontSizeForTest();
        int counted = 0;
        TreePanel.growEstimateAlwaysFitsForTest( true );
        try {
            for( final String layout : new String[] { "root-left", "root-top" } ) {
                show( mf, tp, layout );
                for( int w = 300; w <= 1400; w += 50 ) {
                    final int h = 500;
                    final String at = name + " " + layout + " " + w + " x " + h + " (estimate always fits)";
                    tp.setSize( w, h );
                    fonts.setUserFontSize( user );
                    final long before = tp.labelMeasuresForTest();
                    tp.calcParametersForPainting( w, h );
                    final long measures = tp.labelMeasuresForTest() - before;
                    final int first = fonts.getLargeFont().getSize();
                    tp.calcParametersForPainting( w, h );
                    final int second = fonts.getLargeFont().getSize();
                    tp.calcParametersForPainting( w, h );
                    final int third = fonts.getLargeFont().getSize();
                    if ( ( second != first ) || ( third != first ) ) {
                        fail( ok, at + ": laid out three times, the labels went " + first + ", " + second + ", "
                                + third + " pt" );
                    }
                    if ( ( first < user ) && ( first > min ) ) {
                        ++counted;
                        final long expected = 1 + ( user - first );
                        if ( measures != expected ) {
                            fail( ok, at + ": shrinking from " + user + " to " + first + " pt measured the labels "
                                    + measures + " times, expected " + expected + " (once, and once per size)" );
                        }
                    }
                }
            }
        }
        finally {
            TreePanel.growEstimateAlwaysFitsForTest( false );
        }
        if ( counted == 0 ) {
            fail( ok, name + ": NOT EXERCISED -- no window shrank the labels to a size above the smallest" );
        }
    }

    /** Moves the font slider to {@code size} as the user does: through another value first when it shows that one
     *  already (a slider set to the value it has fires nothing). */
    private static void setSlider( final ControlPanel cp, final int size ) {
        if ( cp.getFontSizeSliderValue() == size ) {
            cp.setFontSizeSliderValue( size + 1 );
        }
        cp.setFontSizeSliderValue( size );
    }

    private static void show( final MainFrame mf, final TreePanel tp, final String layout ) {
        switch ( layout ) {
            case "root-left":
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                break;
            case "root-top":
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_TOP );
                break;
            case "root-bottom":
                mf.typeChanged( mf._rectangular_type_cbmi );
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_BOTTOM );
                break;
            case "circular":
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                mf.typeChanged( mf._circular_type_cbmi );
                break;
            default:
                tp.setTreeOrientation( Options.TREE_ORIENTATION.ROOT_LEFT );
                mf.typeChanged( mf._unrooted_type_cbmi );
                break;
        }
        mf.getMainPanel().getControlPanel().showWhole();
    }

    private static void fail( final boolean[] ok, final String message ) {
        ok[ 0 ] = false;
        System.out.println( "  [WindowLabelFitTest] " + message );
    }
}
