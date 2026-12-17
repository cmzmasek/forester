// Tests for the large-tree shortcuts of the rectangular screen paint with the root at the top or bottom.
//
// FORESTER -- software libraries and applications
// for evolutionary biology research and applications.
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.
//
// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
// Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA

package org.forester.archaeopteryx;

import java.awt.GraphicsEnvironment;
import java.awt.event.InputEvent;
import java.awt.event.KeyEvent;
import java.io.IOException;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.Options.CLADOGRAM_TYPE;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.NodeVisualData;

/**
 * One zoom step reads each whole-tree fact (height, rows, depth, a cladogram's extra steps, the largest tip mark) ONCE
 * and forgets it when the step ends ({@link TreePanel#asOneZoomStep}): on 250,000 tips a wheel notch walked the tree
 * nine times for them. Every way of zooming -- the wheel (plain, Shift, Shift+Alt, several notches at once), the Alt
 * keys, the four buttons -- is driven as the user drives it, in eight states (a phylogram root left / top / bottom, both
 * cladograms, circular, unrooted, a subtree view; one tip wears a mark of its own size), twice: remembering and
 * remembering nothing. The two must leave the same scroll extent, distances, overview scale and scroll position after
 * EVERY step, the remembering one having read no fact twice. Between steps the tree is
 * changed behind the panel's back (a branch longer, a clade collapsed, a tip's mark larger), so a fact kept beyond its
 * step shows. Headful; a green no-op when headless.
 */
public final class ZoomStepTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "ZoomStep: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        final boolean[] ok = { true };
        final MainFrame[] mf = new MainFrame[ 1 ];
        try {
            final Phylogeny phy = tree();
            SwingUtilities.invokeAndWait( () -> {
                mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] {}, new Configuration(), "zoom step" );
                mf[ 0 ]._window.setSize( 900, 700 );
                AptxUtil.addPhylogeniesToTabs( new Phylogeny[] { phy }, "t", "t", mf[ 0 ].getConfiguration(),
                                               mf[ 0 ].getMainPanel() );
            } );
            TestWindows.settle( mf[ 0 ]._window, 900, 700 );
            SwingUtilities.invokeAndWait( () -> run( mf[ 0 ], ok ) );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            ok[ 0 ] = false;
        }
        finally {
            if ( mf[ 0 ] != null ) {
                SwingUtilities.invokeLater( () -> mf[ 0 ]._window.dispose() );
            }
        }
        return ok[ 0 ];
    }

    private static void run( final MainFrame mf, final boolean[] ok ) {
        final ControlPanel cp = mf.getMainPanel().getControlPanel();
        final TreePanel tp = mf.getMainPanel().getCurrentTreePanel();
        final Map<String, Runnable> states = new LinkedHashMap<>();
        states.put( "root left", () -> cp.getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick() );
        states.put( "root top", () -> cp.getLayoutButton( LayoutIcon.Kind.ROOT_TOP ).doClick() );
        states.put( "root bottom", () -> cp.getLayoutButton( LayoutIcon.Kind.ROOT_BOTTOM ).doClick() );
        states.put( "circular", () -> cp.getLayoutButton( LayoutIcon.Kind.CIRCULAR ).doClick() );
        states.put( "unrooted", () -> cp.getLayoutButton( LayoutIcon.Kind.UNROOTED ).doClick() );
        states.put( "lined-up cladogram", () -> {
            cp.getLayoutButton( LayoutIcon.Kind.ROOT_LEFT ).doClick();
            cp.getDisplayAsCladogramRb().doClick();
            tp.getOptions().setCladogramType( CLADOGRAM_TYPE.LINED_UP );
        } );
        states.put( "non-lined-up cladogram", () -> tp.getOptions().setCladogramType( CLADOGRAM_TYPE.NON_LINED_UP ) );
        states.put( "subtree view", () -> {
            cp.getDisplayAsUnalignedPhylogramRb().doClick();
            tp.subTree( tp.getPhylogeny().getRoot().getChildNode( 0 ) );
        } );
        for( final Map.Entry<String, Runnable> s : states.entrySet() ) {
            s.getValue().run();
            final List<String> remembering = drive( mf, tp, cp, true, s.getKey(), ok );
            final List<String> reference = drive( mf, tp, cp, false, s.getKey(), ok );
            int off = 0;
            for( int i = 0; i < remembering.size(); ++i ) {
                if ( !remembering.get( i ).equals( reference.get( i ) ) && ( ++off <= 2 ) ) {
                    fail( ok, s.getKey() + ": a step that remembers must leave what one that does not leaves: "
                            + remembering.get( i ) + " instead of " + reference.get( i ) );
                }
                if ( ( i > 0 ) && remembering.get( i ).substring( remembering.get( i ).indexOf( ':' ) )
                        .equals( remembering.get( i - 1 ).substring( remembering.get( i - 1 ).indexOf( ':' ) ) ) ) {
                    fail( ok, s.getKey() + ": the step did not take: " + remembering.get( i ) );
                }
            }
        }
    }

    /** Every way of zooming once, the tree changed in secret before each; what each step left behind. */
    private static List<String> drive( final MainFrame mf, final TreePanel tp, final ControlPanel cp,
                                       final boolean remember, final String state, final boolean[] ok ) {
        final Map<String, Runnable> steps = new LinkedHashMap<>();
        final int shift = InputEvent.SHIFT_DOWN_MASK;
        final int alt = InputEvent.ALT_DOWN_MASK;
        final boolean radial = tp.isRadialLayout();
        steps.put( "wheel in, 5 notches", () -> ViewRefreshTest.wheel( tp, 0, -5 ) );
        steps.put( "wheel in", () -> ViewRefreshTest.wheel( tp, 0, -1 ) );
        steps.put( "Alt+plus", () -> ViewRefreshTest.key( tp, alt, KeyEvent.VK_PLUS ) );
        if ( !radial ) { // there these turn the tree, which zooms nothing
            steps.put( "Shift+wheel in", () -> ViewRefreshTest.wheel( tp, shift, -2 ) );
            steps.put( "Shift+Alt+wheel in", () -> ViewRefreshTest.wheel( tp, shift | alt, -2 ) );
            steps.put( "Alt+Up", () -> ViewRefreshTest.key( tp, alt, KeyEvent.VK_UP ) );
            steps.put( "Alt+Right", () -> ViewRefreshTest.key( tp, alt, KeyEvent.VK_RIGHT ) );
            steps.put( "X+", () -> cp.getZoomInXButtonForTest().doClick() );
            steps.put( "X-", () -> cp.getZoomOutXButtonForTest().doClick() );
            steps.put( "Alt+Left", () -> ViewRefreshTest.key( tp, alt, KeyEvent.VK_LEFT ) );
            steps.put( "Alt+Down", () -> ViewRefreshTest.key( tp, alt, KeyEvent.VK_DOWN ) );
            steps.put( "Shift+Alt+wheel out", () -> ViewRefreshTest.wheel( tp, shift | alt, 2 ) );
            steps.put( "Shift+wheel out", () -> ViewRefreshTest.wheel( tp, shift, 2 ) );
        }
        steps.put( "Y+", () -> cp.getZoomInYButtonForTest().doClick() );
        steps.put( "Y-", () -> cp.getZoomOutYButtonForTest().doClick() );
        steps.put( "Alt+minus", () -> ViewRefreshTest.key( tp, alt, KeyEvent.VK_MINUS ) );
        steps.put( "wheel out", () -> ViewRefreshTest.wheel( tp, 0, 1 ) );
        final Phylogeny t = tp.getPhylogeny();
        final PhylogenyNode tip = t.getFirstExternalNode();
        final PhylogenyNode clade = t.getRoot().getChildNode( t.getRoot().getNumberOfDescendants() - 1 );
        final double length = tip.getDistanceToParent();
        final NodeVisualData vis = new NodeVisualData();
        vis.setSize( 10 );
        tip.getNodeData().setNodeVisualData( vis );
        cp.setCheckbox( DisplayOption.USE_STYLE, true );
        cp.displayedPhylogenyMightHaveChanged( true );
        mf.showWhole();
        mf._window.validate();
        tp.setNoZoomStepMemoryForTest( !remember );
        // the tree's height and its rows; in a vertical layout the largest tip mark; in a cladogram its steps (the depth,
        // where that setting is on, is the overview's too, whatever is drawn)
        final int facts = 2 + ( tp.isVerticalOrientation() ? 1 : 0 ) + ( ( !radial && !cp.isDrawPhylogram() )
                || ( tp.getOptions().getCladogramType() == CLADOGRAM_TYPE.NON_LINED_UP ) ? 1 : 0 );
        final List<String> out = new ArrayList<>();
        int max = 0;
        int n = 0;
        for( final Map.Entry<String, Runnable> s : steps.entrySet() ) {
            ++n;
            tip.setDistanceToParent( length + ( n * 0.4 ) );
            clade.setCollapse( ( n % 2 ) == 0 );
            vis.setSize( 10 + ( 2 * n ) );
            final int before = tp.zoomStepScansForTest();
            s.getValue().run();
            final int scans = tp.zoomStepScansForTest() - before;
            max = Math.max( max, scans );
            if ( remember && ( ( scans < 1 ) || ( scans > facts ) ) ) {
                fail( ok, state + ", " + s.getKey() + ": the step reads each fact of the tree at most once: " + scans
                        + " readings of " + facts );
            }
            mf._window.validate();
            out.add( s.getKey() + ": " + tp.zoomStateForTest()
                    + ( radial ? " diameter " + tp.radialDiameter() : "" ) );
        }
        if ( !remember && ( max <= facts ) ) {
            fail( ok, state + ": precondition: without the memory a step reads facts again: at most " + max );
        }
        if ( !radial && !tp.isOvOn() ) {
            fail( ok, state + ": precondition: zoomed in, the overview is on" );
        }
        tp.setNoZoomStepMemoryForTest( false );
        tip.setDistanceToParent( length );
        tip.getNodeData().setNodeVisualData( null );
        clade.setCollapse( false );
        cp.displayedPhylogenyMightHaveChanged( true );
        return out;
    }

    /** 64 tips, every branch long enough to tell; one single-child node, the extra step of a lined-up cladogram. */
    private static Phylogeny tree() throws IOException {
        final StringBuilder sb = new StringBuilder();
        nest( sb, 6, new int[] { 0 } );
        return Phylogeny.createInstanceFromNhxString( "(((" + sb + ")one:0.3):0.2,(x:0.4,(y:0.2,z:0.3):0.2):0.5);" );
    }

    private static void nest( final StringBuilder sb, final int depth, final int[] n ) {
        if ( depth == 0 ) {
            sb.append( "tip" ).append( ++n[ 0 ] ).append( ":0." ).append( 1 + ( n[ 0 ] % 7 ) );
            return;
        }
        sb.append( "(" );
        nest( sb, depth - 1, n );
        sb.append( "," );
        nest( sb, depth - 1, n );
        sb.append( "):0.2" );
    }

    private static void fail( final boolean[] ok, final String message ) {
        System.out.println( "  [ZoomStepTest] " + message );
        ok[ 0 ] = false;
    }
}
