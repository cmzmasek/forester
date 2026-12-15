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
import java.awt.Rectangle;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import java.awt.event.KeyListener;
import java.awt.event.MouseEvent;
import java.awt.event.MouseWheelEvent;
import java.io.File;
import java.util.ArrayList;
import java.util.List;
import java.util.function.DoubleSupplier;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.PHYLOGENY_GRAPHICS_TYPE;
import org.forester.io.parsers.phyloxml.PhyloXmlParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyMethods;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * A zoom, a radial rotation or a resized overview moves the VIEW and nothing else, so it refreshes through
 * {@link ControlPanel#displayedViewChanged()}: what follows the view is refreshed, what the tree alone yields is NOT
 * re-derived (one wheel notch on 250,000 tips spent 1.1 s doing that, 2026-12-15). Every path that only moves the view
 * is driven the way the user drives it -- the wheel (plain, Shift, Shift+Alt), the Alt+arrow and Alt+-/+ keys, the four
 * zoom buttons, the S/A rotation keys, the overview's I/U keys -- in the rectangular layout and in both radial ones,
 * and each must (1) TAKE (a distance, the diameter, the angle or the overview's size changes) and (2) leave five things
 * as they were: the Color-by scheme and the annotation columns (the same objects), the longest distance to the root,
 * the depth the radial layouts divide by, and the "uncollapse all" button. Each path is judged on its own: a full
 * refresh, then the tree changed in secret (a branch 10 longer, a clade collapsed or uncollapsed, no refresh), so a
 * path that re-derived any of them would show it. One exception, named: a RADIAL zoom runs the layout fit
 * (ControlPanel.zoomRadial, for the label room at the new diameter), and the fit sets the depth itself -- so the
 * depth is not asked of those paths; their rotations are asked everything. The control: the full refresh
 * ({@link ControlPanel#displayedPhylogenyMightHaveChanged}) re-derives all five after the same secret change, so each
 * check can fail. Headful; a green no-op when headless.
 */
public final class ViewRefreshTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "ViewRefresh: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        rectangular( ok );
        radial( ok, PHYLOGENY_GRAPHICS_TYPE.CIRCULAR );
        radial( ok, PHYLOGENY_GRAPHICS_TYPE.UNROOTED );
        return ok[ 0 ];
    }

    /** What the tree alone yields, as the panel holds it. */
    private static final class Seen {

        final Object  scheme;
        final Object  columns;
        final double  max_distance;
        final int     depth;
        final boolean uncollapse_enabled;

        Seen( final TreePanel tp ) {
            scheme = tp.getPropertyColorScheme();
            columns = tp.annotationColumnsForTest();
            max_distance = tp.getMaxDistanceToRootForTest();
            depth = tp.storedCircMaxDepthForTest();
            uncollapse_enabled = tp.getControlPanel().uncollapseAllButtonForTest().isEnabled();
        }

        /** Where this differs from {@code before}, by name; empty when nothing was re-derived. */
        String differences( final Seen before, final boolean ask_depth ) {
            final StringBuilder sb = new StringBuilder();
            if ( scheme != before.scheme ) {
                sb.append( " the Color-by scheme was rebuilt;" );
            }
            if ( columns != before.columns ) {
                sb.append( " the annotation columns were rebuilt;" );
            }
            if ( Double.compare( max_distance, before.max_distance ) != 0 ) {
                sb.append( " the longest distance to the root was recomputed (" + before.max_distance + " -> "
                        + max_distance + ");" );
            }
            if ( ask_depth && ( depth != before.depth ) ) {
                sb.append( " the depth was recomputed (" + before.depth + " -> " + depth + ");" );
            }
            if ( uncollapse_enabled != before.uncollapse_enabled ) {
                sb.append( " the uncollapse-all button was re-asked;" );
            }
            return sb.toString();
        }
    }

    /** One way of moving the view, and the number that says it moved. */
    private static final class Path {

        final String         name;
        final Runnable       drive;
        final DoubleSupplier measure;
        final boolean        fits;   // runs the layout fit, which sets the depth itself (a radial zoom)

        Path( final String name, final Runnable drive, final DoubleSupplier measure ) {
            this( name, drive, measure, false );
        }

        Path( final String name, final Runnable drive, final DoubleSupplier measure, final boolean fits ) {
            this.name = name;
            this.drive = drive;
            this.measure = measure;
            this.fits = fits;
        }
    }

    private static void rectangular( final boolean[] ok ) {
        withTree( ok, "rectangular", null, ( frame, tp, secret ) -> {
            final ControlPanel cp = tp.getControlPanel();
            // zoomed in first: the overview is on only while the panel is larger than the view (its I/U keys)
            for( int i = 0; i < 6; ++i ) {
                wheel( tp, 0, -1 );
            }
            final List<Path> paths = new ArrayList<>();
            final DoubleSupplier y = () -> tp.getYdistance();
            final DoubleSupplier x = () -> tp.getXcorrectionFactor();
            paths.add( new Path( "wheel, in", () -> wheel( tp, 0, -1 ), y ) );
            paths.add( new Path( "wheel, out", () -> wheel( tp, 0, 1 ), y ) );
            paths.add( new Path( "Shift+wheel (vertical), in", () -> wheel( tp, InputEvent.SHIFT_DOWN_MASK, -1 ), y ) );
            paths.add( new Path( "Shift+wheel (vertical), out", () -> wheel( tp, InputEvent.SHIFT_DOWN_MASK, 1 ), y ) );
            paths.add( new Path( "Shift+Alt+wheel (horizontal), in",
                                 () -> wheel( tp, InputEvent.SHIFT_DOWN_MASK | InputEvent.ALT_DOWN_MASK, -1 ), x ) );
            paths.add( new Path( "Shift+Alt+wheel (horizontal), out",
                                 () -> wheel( tp, InputEvent.SHIFT_DOWN_MASK | InputEvent.ALT_DOWN_MASK, 1 ), x ) );
            paths.add( new Path( "Alt+Up", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_UP ), y ) );
            paths.add( new Path( "Alt+Down", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_DOWN ), y ) );
            paths.add( new Path( "Alt+Right", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_RIGHT ), x ) );
            paths.add( new Path( "Alt+Left", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_LEFT ), x ) );
            paths.add( new Path( "Alt+plus", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_PLUS ), y ) );
            paths.add( new Path( "Alt+minus", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_MINUS ), y ) );
            paths.add( new Path( "button X+", () -> cp.getZoomInXButtonForTest().doClick(), x ) );
            paths.add( new Path( "button X-", () -> cp.getZoomOutXButtonForTest().doClick(), x ) );
            paths.add( new Path( "button Y+", () -> cp.getZoomInYButtonForTest().doClick(), y ) );
            paths.add( new Path( "button Y-", () -> cp.getZoomOutYButtonForTest().doClick(), y ) );
            final DoubleSupplier ov = () -> tp.ovMaxWidthForTest();
            paths.add( new Path( "overview larger (I)", () -> key( tp, 0, KeyEvent.VK_I ), ov ) );
            paths.add( new Path( "overview smaller (U)", () -> key( tp, 0, KeyEvent.VK_U ), ov ) );
            if ( !tp.isOvOn() ) {
                fail( ok, "rectangular: the overview must be on after zooming in (its I/U keys are driven)" );
            }
            drivePaths( ok, "rectangular", tp, secret, paths );
        } );
    }

    private static void radial( final boolean[] ok, final PHYLOGENY_GRAPHICS_TYPE type ) {
        withTree( ok, type.toString(), type, ( frame, tp, secret ) -> {
            final ControlPanel cp = tp.getControlPanel();
            final List<Path> paths = new ArrayList<>();
            final DoubleSupplier d = () -> tp.radialDiameter();
            final DoubleSupplier a = () -> tp.getStartingAngle();
            paths.add( new Path( "wheel, in", () -> wheel( tp, 0, -1 ), d, true ) );
            paths.add( new Path( "wheel, out", () -> wheel( tp, 0, 1 ), d, true ) );
            paths.add( new Path( "Shift+wheel (rotate), one way", () -> wheel( tp, InputEvent.SHIFT_DOWN_MASK, -1 ), a ) );
            paths.add( new Path( "Shift+wheel (rotate), the other", () -> wheel( tp, InputEvent.SHIFT_DOWN_MASK, 1 ), a ) );
            paths.add( new Path( "S (rotate)", () -> key( tp, 0, KeyEvent.VK_S ), a ) );
            paths.add( new Path( "A (rotate)", () -> key( tp, 0, KeyEvent.VK_A ), a ) );
            paths.add( new Path( "Alt+plus", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_PLUS ), d, true ) );
            paths.add( new Path( "Alt+minus", () -> key( tp, InputEvent.ALT_DOWN_MASK, KeyEvent.VK_MINUS ), d, true ) );
            paths.add( new Path( "button X+ (rotate)", () -> cp.getZoomInXButtonForTest().doClick(), a ) );
            paths.add( new Path( "button X- (rotate)", () -> cp.getZoomOutXButtonForTest().doClick(), a ) );
            paths.add( new Path( "button + (zoom)", () -> cp.getZoomInYButtonForTest().doClick(), d, true ) );
            paths.add( new Path( "button - (zoom)", () -> cp.getZoomOutYButtonForTest().doClick(), d, true ) );
            drivePaths( ok, type.toString(), tp, secret, paths );
        } );
    }

    /** The secret changes: a tip's branch, made longer each time, and a clade whose collapse changes the depth. */
    private static final class Secret {

        final PhylogenyNode tip;
        final PhylogenyNode clade;

        Secret( final PhylogenyNode tip, final PhylogenyNode clade ) {
            this.tip = tip;
            this.clade = clade;
        }

        /** Refreshed, so the panel holds the truth; then the truth changed behind its back. */
        void apply( final TreePanel tp ) {
            tp.getControlPanel().displayedPhylogenyMightHaveChanged( false );
            tip.setDistanceToParent( tip.getDistanceToParent() + 10 );
            clade.setCollapse( !clade.isCollapse() );
        }
    }

    /** Each path must take and must re-derive nothing; the full refresh, after the same secret change, all five. */
    private static void drivePaths( final boolean[] ok, final String layout, final TreePanel tp, final Secret secret,
                                    final List<Path> paths ) {
        for( final Path p : paths ) {
            secret.apply( tp );
            final Seen before = new Seen( tp );
            final double m0 = p.measure.getAsDouble();
            p.drive.run();
            final double m1 = p.measure.getAsDouble();
            if ( Double.compare( m0, m1 ) == 0 ) {
                fail( ok, layout + ", " + p.name + ": did not take (still " + m0 + ")" );
            }
            final String diff = new Seen( tp ).differences( before, !p.fits );
            if ( !diff.isEmpty() ) {
                fail( ok, layout + ", " + p.name + " only moves the view, yet" + diff );
            }
        }
        // the control: a full refresh re-derives each of them, so each check above could fail
        secret.apply( tp );
        final Seen before = new Seen( tp );
        tp.getControlPanel().displayedPhylogenyMightHaveChanged( false );
        final Seen after = new Seen( tp );
        if ( after.scheme == before.scheme ) {
            fail( ok, layout + ": the full refresh must rebuild the Color-by scheme" );
        }
        if ( after.columns == before.columns ) {
            fail( ok, layout + ": the full refresh must rebuild the annotation columns" );
        }
        if ( Double.compare( after.max_distance, before.max_distance ) == 0 ) {
            fail( ok, layout + ": the full refresh must recompute the longest distance to the root" );
        }
        if ( after.depth == before.depth ) {
            fail( ok, layout + ": the full refresh must recompute the depth" );
        }
        if ( after.uncollapse_enabled == before.uncollapse_enabled ) {
            fail( ok, layout + ": the full refresh must re-ask the uncollapse-all button" );
        }
    }

    private interface Body {

        void run( MainFrame frame, TreePanel tp, Secret secret ) throws Exception;
    }

    /**
     * The Color-by demo, opened as File > Open opens it (Color by is picked on load), with a colour-strip column, in
     * {@code type} (null = as it opens), fully refreshed; and the two secret changes, each checked to change what it
     * should (a longer branch the longest distance to the root, the clade's collapse the depth), then put back.
     */
    private static void withTree( final boolean[] ok, final String what, final PHYLOGENY_GRAPHICS_TYPE type,
                                  final Body body ) {
        try {
            final File file = new File( System.getProperty( "user.dir" ), "forester/demo/color-by-property.xml" );
            if ( !file.exists() ) {
                fail( ok, "demo tree missing: " + file.getAbsolutePath() );
                return;
            }
            final Phylogeny phy = ParserBasedPhylogenyFactory.getInstance()
                    .create( file, PhyloXmlParser.createPhyloXmlParser() )[ 0 ];
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] {}, new Configuration(), "viewrefresh" ) );
            SwingUtilities.invokeAndWait( () -> {
                final MainFrame frame = mf[ 0 ];
                try {
                    AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, file.getName(), file.getAbsolutePath(),
                                                   frame.getConfiguration(), frame.getMainPanel() );
                    final TreePanel tp = frame.getMainPanel().getCurrentTreePanel();
                    if ( type == PHYLOGENY_GRAPHICS_TYPE.CIRCULAR ) {
                        frame.typeChanged( frame._circular_type_cbmi );
                    }
                    else if ( type == PHYLOGENY_GRAPHICS_TYPE.UNROOTED ) {
                        frame.typeChanged( frame._unrooted_type_cbmi );
                    }
                    if ( ( type != null ) && ( tp.getPhylogenyGraphicsType() != type ) ) {
                        fail( ok, what + ": the layout did not switch (" + tp.getPhylogenyGraphicsType() + ")" );
                        return;
                    }
                    final List<AnnotationColumns.ColumnSpec> specs = new ArrayList<>();
                    specs.add( new AnnotationColumns.ColumnSpec( "data:host", AnnotationColumns.Type.COLOR_STRIP ) );
                    tp.setAnnotationColumns( specs );
                    tp.getControlPanel().displayedPhylogenyMightHaveChanged( false );
                    if ( ( tp.getPropertyColorScheme() == null ) || ( tp.annotationColumnsForTest() == null ) ) {
                        fail( ok, what + ": the fixture needs a Color-by field picked on load and a column" );
                        return;
                    }
                    if ( tp.getControlPanel().uncollapseAllButtonForTest().isEnabled() ) {
                        fail( ok, what + ": the fixture must start with nothing collapsed" );
                        return;
                    }
                    final Phylogeny t = tp.getPhylogeny();
                    // a tip whose branch, 10 longer, makes it the farthest (and each further 10 farther still) ...
                    final double max0 = PhylogenyMethods.calculateMaxDistanceToRoot( t );
                    final PhylogenyNode tip = t.getFirstExternalNode();
                    tip.setDistanceToParent( Math.max( 0, tip.getDistanceToParent() ) );
                    tip.setDistanceToParent( tip.getDistanceToParent() + 10 );
                    if ( !( PhylogenyMethods.calculateMaxDistanceToRoot( t ) > max0 ) ) {
                        fail( ok, what + ": the longer branch must lengthen the longest distance to the root" );
                        return;
                    }
                    tip.setDistanceToParent( tip.getDistanceToParent() - 10 );
                    // ... and a clade that holds the deepest tip, so collapsing it changes the depth
                    final int depth0 = PhylogenyMethods.calculateMaxDepthConsiderCollapsed( t );
                    PhylogenyNode clade = null;
                    for( final PhylogenyNodeIterator it = t.iteratorPreorder(); it.hasNext(); ) {
                        final PhylogenyNode n = it.next();
                        if ( !n.isRoot() && !n.isExternal() ) {
                            n.setCollapse( true );
                            final boolean changes = PhylogenyMethods.calculateMaxDepthConsiderCollapsed( t ) != depth0;
                            n.setCollapse( false );
                            if ( changes ) {
                                clade = n;
                                break;
                            }
                        }
                    }
                    if ( clade == null ) {
                        fail( ok, what + ": no clade of the fixture changes the depth when collapsed" );
                        return;
                    }
                    body.run( frame, tp, new Secret( tip, clade ) );
                }
                catch ( final Throwable e ) {
                    e.printStackTrace();
                    fail( ok, what + ": unexpected " + e );
                }
                finally {
                    frame.dispose();
                }
            } );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok[ 0 ] = TestFail.here();
        }
    }

    /** One wheel notch at the middle of the view, as the toolkit delivers it (negative rotation = away = zoom in). */
    private static void wheel( final TreePanel tp, final int modifiers, final int rotation ) {
        final Rectangle vr = tp.getVisibleRect();
        tp.mouseWheelMoved( new MouseWheelEvent( tp, MouseEvent.MOUSE_WHEEL, System.currentTimeMillis(), modifiers,
                                                 vr.x + ( vr.width / 2 ), vr.y + ( vr.height / 2 ), 0, false,
                                                 MouseWheelEvent.WHEEL_UNIT_SCROLL, 1, rotation ) );
    }

    /** A key press through the panel's own key listeners (the app's hand-dispatched shortcuts). */
    private static void key( final TreePanel tp, final int modifiers, final int code ) {
        final KeyEvent e = new KeyEvent( tp, KeyEvent.KEY_PRESSED, System.currentTimeMillis(), modifiers, code,
                                         KeyEvent.CHAR_UNDEFINED );
        for( final KeyListener kl : tp.getKeyListeners() ) {
            kl.keyPressed( e );
        }
    }

    private static void fail( final boolean[] ok, final String msg ) {
        System.out.println( "  [ViewRefreshTest] " + msg );
        ok[ 0 ] = false;
    }

    private ViewRefreshTest() {
    }
}
