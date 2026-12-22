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

import javax.swing.SwingUtilities;

import org.forester.io.parsers.nhx.NHXParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * GUI integration test of {@link TreePanel#deleteFromShownTree}: a deletion in the window hands a merged node's
 * branch events to its child, and does NOT where the merge stays inside a subtree view (the view's root is a
 * parentless copy: a node replaced at the view's root or directly below it is still in the whole tree, with its
 * events, when the user returns to it -- its child must not state them a second time). Guarded to a no-op on a
 * headless box.
 */
public final class DeleteInViewEventsTest {

    private static final String EV = "aptx:branch_event";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "DeleteInViewEvents: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( GraphicsEnvironment.isHeadless() ) {
            return true; // GUI integration test; needs a display toolkit
        }
        try {
            // whole tree: the merge is for good, the child takes the events
            return run( null, "A", false, "B", "S:D614G", 1 )
                    // a view DEEP enough: w merges into E under v, which is in the view as itself
                    && run( "z", "D", false, "E", "nuc:A1G", 1 )
                    // the node replaced is the view's root copy: y stays in the whole tree with its event
                    && run( "y", "A", false, "y", "S:D614G", 1 )
                    // the node replaced hangs from the view's root copy: w stays in the whole tree with its event
                    && run( "v", "D", false, "w", "nuc:A1G", 1 )
                    // Delete Node on a child of the view's root copy: likewise
                    && run( "v", "w", true, "w", "nuc:A1G", 1 )
                    // Delete Node in the whole tree: each child states the removed node's event
                    && run( null, "w", true, "D", "nuc:A1G", 2 );
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    private static void event( final PhylogenyNode n, final String value ) {
        n.getNodeData().setProperties( new PropertiesList() );
        n.getNodeData().getProperties().addProperty( new Property( EV, value, "", "xsd:string", AppliesTo.PARENT_BRANCH ) );
    }

    private static boolean states( final PhylogenyNode n, final String value ) {
        final PropertiesList pl = n.getNodeData().getProperties();
        if ( pl != null ) {
            for( final Property p : pl.getProperties() ) {
                if ( EV.equals( p.getRef() ) && value.equals( p.getValue() ) ) {
                    return true;
                }
            }
        }
        return false;
    }

    /**
     * Opens ((A,B)y,(C,((D,E)w,F)v)z)r with an event on y, w and z, shows the view on {@code view} (null: the whole
     * tree), deletes {@code delete} (the node alone with {@code node_only}), returns to the whole tree, and expects
     * {@code value} on the node named {@code holder} and on {@code times} nodes of the whole tree in all.
     */
    private static boolean run( final String view, final String delete, final boolean node_only, final String holder,
                                final String value, final int times ) throws Exception {
        final Phylogeny phy = ParserBasedPhylogenyFactory.getInstance()
                .create( "((A:1,B:1)y:1,(C:1,((D:1,E:1)w:1,F:1)v:1)z:1)r", new NHXParser() )[ 0 ];
        event( phy.getNode( "y" ), "S:D614G" );
        event( phy.getNode( "w" ), "nuc:A1G" );
        event( phy.getNode( "z" ), "nuc:C2T" );
        final PhylogenyNode holder_node = phy.getNode( holder );
        final MainFrame[] mf = new MainFrame[ 1 ];
        SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                .createInstance( new Phylogeny[] { phy }, new Configuration(), "delete in view" ) );
        final boolean[] ok = { true };
        final String what = ( node_only ? "Delete Node " : "Delete Subtree " ) + delete + ( view == null ? "" : " in the view on " + view );
        SwingUtilities.invokeAndWait( () -> {
            final TreePanel tp = mf[ 0 ].getMainPanel().getCurrentTreePanel();
            if ( view != null ) {
                tp.subTree( tp.getPhylogeny().getNode( view ) );
                if ( !tp.isCurrentTreeIsSubtree() ) {
                    ok[ 0 ] = TestFail.here( what + ": precondition, the view should be shown" );
                }
            }
            final int nodes = tp.getPhylogeny().getNodeCount();
            tp.deleteNodeOrSubtreeConfirmed( tp.getPhylogeny().getNode( delete ), node_only );
            if ( tp.getPhylogeny().getNodeCount() >= nodes ) {
                ok[ 0 ] = TestFail.here( what + ": precondition, the deletion should have taken a node off the tree shown" );
            }
            if ( view != null ) {
                tp.superTree();
                if ( tp.isCurrentTreeIsSubtree() ) {
                    ok[ 0 ] = TestFail.here( what + ": precondition, back on the whole tree" );
                }
            }
            int stated = 0;
            final StringBuilder where = new StringBuilder();
            for( final PhylogenyNodeIterator it = tp.getPhylogeny().iteratorPreorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( states( n, value ) ) {
                    ++stated;
                    where.append( ' ' ).append( n.getName() );
                }
            }
            if ( ( stated != times ) || !states( holder_node, value ) ) {
                ok[ 0 ] = TestFail.here( what + ": " + value + " should be stated " + times + " time(s) in the whole tree, on "
                        + holder + " among them; it is stated on:" + where );
            }
            mf[ 0 ].dispose();
        } );
        return ok[ 0 ];
    }
}
