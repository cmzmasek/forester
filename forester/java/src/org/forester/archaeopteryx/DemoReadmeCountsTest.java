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

import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.io.File;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

import javax.swing.SwingUtilities;

import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * What {@code forester/demo/README.md} (and each demo file's own description) says a user will SEE, checked where the
 * user sees it: the demo opened as File &gt; Open opens it, in a window of the size the sentence names, switched with
 * the menu items and checkboxes the sentence names, and painted as the screen paints it.
 * <p>
 * The window is only nominal: the tree panel inside it is what the control panel, the menu bar and the platform's GUI
 * font leave, a few pixels different on every system. So each sentence is checked at the named size AND 20 px either
 * side, and what it says has to hold at all three -- which is why two of them give a share rather than a count (the
 * crowded radiation draws 5 to 9 numbers across that range on macOS and 11 to 14 on Linux; the nest drops 28 to 30
 * symbols). Earlier both quoted an exact count from a test harness that drew the tree without its tip names at a
 * square canvas: 16 numbers drawn where the window showed 3 (in Arial Unicode MS, the font the suite then drew in) or
 * 7 (in the application's Source Sans 3), and 24 symbols dropped where it dropped 29.
 * <p>
 * A window the screen cannot hold (a 1024x768 build machine, an 1100x850 window) is reported as NOT CHECKED, loudly,
 * rather than measured at whatever size the system allowed. Headful; a green no-op when headless.
 */
public final class DemoReadmeCountsTest {

    private static final int[][] AROUND = { { -20, -10 }, { 0, 0 }, { 20, 15 } };

    /** Measurements that threw: a null from {@link #open} must never pass for a size the screen refused. */
    private static int _errors;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "DemoReadmeCounts: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        try {
            boolean ok = true;
            _errors = 0;
            ok &= radialNumbersCrowdedOk();
            ok &= radialNumbersFitOk();
            ok &= radialLabelsCrowdedOk();
            ok &= zeroLengthNestOk();
            return ok & ck( _errors == 0, _errors + " measurement(s) threw" );
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "threw: " + e );
        }
    }

    /** "at a 900×600 window fewer than half of the 32 are drawn, all of them on the longer spokes; the others are dropped
     *  where they would cross a spoke or another number" (Unrooted, Branch Lengths on). Measured: 5 to 9 drawn on macOS
     *  across the range, 11 to 14 on Linux, whose undecorated Xvfb window leaves the panel ~28 px taller; and at 20 px
     *  over, two of eighteen dropped there for another number, not a spoke. */
    private static boolean radialNumbersCrowdedOk() throws Exception {
        boolean ok = true;
        int checked = 0;
        for( final int[] d : AROUND ) {
            final Seen s = open( "radial-numbers-crowded.xml", 900 + d[ 0 ], 600 + d[ 1 ], "unrooted", "lengths", null );
            if ( s == null ) {
                continue;
            }
            ++checked;
            final String at = "radial-numbers-crowded.xml at " + s.window;
            ok &= ck( ( s.numbers_drawn + s.numbers_suppressed ) == 32, at + ": precondition -- all 32 numbers were "
                    + "placed or dropped, got " + s.numbers_drawn + " + " + s.numbers_suppressed );
            ok &= ck( ( s.numbers_drawn >= 1 ) && ( ( s.numbers_drawn * 2 ) < 32 ), at + ": fewer than half of the 32 "
                    + "are drawn (and some are), got " + s.numbers_drawn );
            ok &= ck( ( s.numbers_for_branch >= 1 ) && ( s.numbers_for_label == 0 ), at + ": the others are dropped "
                    + "where they would cross a spoke (some are) or another number -- not for a label; got "
                    + s.numbers_for_branch + " for a spoke, " + s.numbers_for_label + " for a label, of "
                    + s.numbers_suppressed );
            ok &= ck( !s.granted_lengths.isEmpty() && ( Collections.min( s.granted_lengths ) > s.median_length ),
                      at + ": the numbers drawn are all on the longer spokes (longer than the median " + s.median_length
                              + "), got lengths " + s.granted_lengths );
        }
        return ok & ck( checked > 0, "radial-numbers-crowded.xml: precondition -- at least one window size was measured" );
    }

    /** "In the Unrooted layout with Branch Length Values on, every number sits beside its own spoke and none is dropped". */
    private static boolean radialNumbersFitOk() throws Exception {
        boolean ok = true;
        int checked = 0;
        for( final int[] d : AROUND ) {
            final Seen s = open( "radial-numbers-fit.xml", 900 + d[ 0 ], 600 + d[ 1 ], "unrooted", "lengths", null );
            if ( s == null ) {
                continue;
            }
            ++checked;
            ok &= ck( ( s.numbers_drawn == 10 ) && ( s.numbers_suppressed == 0 ), "radial-numbers-fit.xml at " + s.window
                    + ": all ten numbers are drawn and none is dropped, got " + s.numbers_drawn + " drawn, "
                    + s.numbers_suppressed + " dropped" );
        }
        return ok & ck( checked > 0, "radial-numbers-fit.xml: precondition -- at least one window size was measured" );
    }

    /** "at a 1100×850 window 72 of the 96 names are drawn and 24 hidden" (Unrooted). */
    private static boolean radialLabelsCrowdedOk() throws Exception {
        boolean ok = true;
        for( final int[] d : AROUND ) {
            final Seen s = open( "radial-labels-crowded.xml", 1100 + d[ 0 ], 850 + d[ 1 ], "unrooted", null, null );
            if ( s == null ) {
                continue;
            }
            ok &= ck( ( s.labels_drawn == 72 ) && ( s.labels_hidden == 24 ), "radial-labels-crowded.xml at " + s.window
                    + ": 72 of the 96 names are drawn and 24 hidden, got " + s.labels_drawn + " / " + s.labels_hidden );
        }
        return ok; // a screen smaller than 1100x850 measures none of the three: reported, not failed
    }

    /** "at a 900×600 window 30 of the 41 numbers are dropped and, with Show support as: size-scaled dots, about half of
     *  the 61 symbols" -- the support numbers are shown when the tree opens, the symbols only once asked for. */
    private static boolean zeroLengthNestOk() throws Exception {
        boolean ok = true;
        int checked = 0;
        for( final int[] d : AROUND ) {
            final Seen as_opened = open( "zero-length-nest.xml", 900 + d[ 0 ], 600 + d[ 1 ], null, null, null );
            final Seen scaled = open( "zero-length-nest.xml", 900 + d[ 0 ], 600 + d[ 1 ], null, null,
                                      Options.SUPPORT_VISUALIZATION.SIZE_SCALED );
            if ( ( as_opened == null ) || ( scaled == null ) ) {
                continue;
            }
            ++checked;
            final String at = "zero-length-nest.xml at " + as_opened.window;
            ok &= ck( ( as_opened.numbers_suppressed == 30 ) && ( ( as_opened.numbers_drawn + as_opened.numbers_suppressed ) == 41 ),
                      at + ": 30 of the 41 numbers are dropped, got " + as_opened.numbers_suppressed + " of "
                              + ( as_opened.numbers_drawn + as_opened.numbers_suppressed ) );
            ok &= ck( ( as_opened.symbols_drawn + as_opened.symbols_suppressed ) == 0, at + ": as opened, no support "
                    + "symbol is drawn -- the sentence says to ask for them -- got " + as_opened.symbols_drawn );
            final int all = scaled.symbols_drawn + scaled.symbols_suppressed;
            ok &= ck( all == 61, at + ": precondition -- 61 symbols placed or dropped with size-scaled dots, got " + all );
            ok &= ck( ( ( scaled.symbols_suppressed * 10 ) >= ( all * 4 ) ) && ( ( scaled.symbols_suppressed * 10 ) <= ( all * 6 ) ),
                      at + ": with size-scaled dots about half of the 61 symbols are dropped (40 to 60 %), got "
                              + scaled.symbols_suppressed );
        }
        return ok & ck( checked > 0, "zero-length-nest.xml: precondition -- at least one window size was measured" );
    }

    /** What one paint of a demo, opened and set up as a user would, drew and dropped. */
    private static final class Seen {

        String       window;
        int          labels_drawn, labels_hidden;
        int          numbers_drawn, numbers_suppressed, numbers_for_branch, numbers_for_label;
        int          symbols_drawn, symbols_suppressed;
        List<Double> granted_lengths = new ArrayList<>();
        double       median_length;
    }

    /**
     * Opens {@code name} as File &gt; Open does, in a {@code w} x {@code h} window; {@code layout} "unrooted" picks
     * View &gt; Unrooted from the menu; {@code tick} "lengths" turns Branch Lengths on as its checkbox does;
     * {@code support} sets Show support as. Null when the screen would not let the window be that size.
     */
    private static Seen open( final String name, final int w, final int h, final String layout, final String tick,
                              final Options.SUPPORT_VISUALIZATION support ) throws Exception {
        final File file = new File( System.getProperty( "user.dir" ), "forester/demo/" + name );
        if ( !file.exists() ) {
            fail( "demo missing: " + file );
            return null;
        }
        final Configuration conf = new Configuration();
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[ 0 ], conf, "readme" ) );
        final Seen[] seen = { null };
        SwingUtilities.invokeAndWait( () -> {
            final MainFrame frame = mf[ 0 ];
            try {
                frame._window.setSize( w, h );
                frame._window.validate();
                if ( ( frame._window.getWidth() != w ) || ( frame._window.getHeight() != h ) ) {
                    System.out.println( "  [DemoReadmeCountsTest] NOT CHECKED: " + name + " at " + w + "x" + h
                            + " -- this screen gives the window " + frame._window.getWidth() + "x"
                            + frame._window.getHeight() );
                    return;
                }
                AptxUtil.addPhylogeniesToTabs( FigureRenderer.readTrees( file ), file.getName(), file.getAbsolutePath(),
                                               conf, frame.getMainPanel() );
                frame._window.validate();
                final TreePanel tp = frame.getMainPanel().getCurrentTreePanel();
                if ( "unrooted".equals( layout ) ) {
                    frame._unrooted_type_cbmi.doClick();
                }
                if ( "lengths".equals( tick ) && !tp.shows( DisplayOption.WRITE_BRANCH_LENGTH_VALUES ) ) {
                    tp.getControlPanel().setCheckbox( DisplayOption.WRITE_BRANCH_LENGTH_VALUES, true );
                }
                if ( support != null ) {
                    frame.getOptions().setSupportVisualization( support );
                }
                frame._window.validate();
                tp.setRecordRadialNumberClaimsForTest( true );
                tp.setRecordLabelBoxesForTest( true );
                final BufferedImage img = new BufferedImage( tp.getWidth(), tp.getHeight(), BufferedImage.TYPE_INT_RGB );
                final Graphics2D g = img.createGraphics();
                tp.paint( g );
                g.dispose();
                final Seen s = new Seen();
                s.window = w + "x" + h + " (tree panel " + tp.getWidth() + "x" + tp.getHeight() + ")";
                s.labels_drawn = tp.labelsDrawnForTest();
                s.labels_hidden = tp.labelsHiddenForTest();
                s.numbers_drawn = tp.numbersDrawnForTest();
                s.numbers_suppressed = tp.numbersSuppressedForTest();
                s.numbers_for_branch = tp.numbersRefusedForBranchesForTest();
                s.numbers_for_label = tp.numbersRefusedForLabelsForTest();
                s.symbols_drawn = tp.symbolsDrawnForTest();
                s.symbols_suppressed = tp.symbolsSuppressedForTest();
                final List<Double> lengths = new ArrayList<>();
                for( final PhylogenyNode tip : tp.getPhylogeny().getExternalNodes() ) {
                    lengths.add( tip.getDistanceToParent() );
                    final float[] claim = tp.radialNumberClaimForTest( tip );
                    if ( ( claim != null ) && ( claim[ 10 ] == 1f ) ) { // [10]: granted (TreePanel.radialNumberClaimForTest)
                        s.granted_lengths.add( tip.getDistanceToParent() );
                    }
                }
                Collections.sort( lengths );
                s.median_length = lengths.isEmpty() ? 0 : lengths.get( lengths.size() / 2 );
                seen[ 0 ] = s;
            }
            catch ( final Exception e ) {
                e.printStackTrace();
                ++_errors;
                fail( name + " at " + w + "x" + h + ": threw " + e );
            }
            finally {
                frame.dispose();
            }
        } );
        return seen[ 0 ];
    }

    private static boolean ck( final boolean condition, final String what ) {
        if ( !condition ) {
            System.out.println( "  [DemoReadmeCountsTest] " + what );
        }
        return condition;
    }

    private static boolean fail( final String what ) {
        System.out.println( "  [DemoReadmeCountsTest] " + what );
        return false;
    }

    private DemoReadmeCountsTest() {
    }
}
