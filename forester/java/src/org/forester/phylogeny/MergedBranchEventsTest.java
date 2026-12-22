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

package org.forester.phylogeny;

import java.util.ArrayList;
import java.util.List;

import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * Headless test of {@link MergedBranchEvents}: a node removed so that its branch becomes part of a child's hands
 * that child its branch events, ahead of the child's own -- through {@link Phylogeny#deleteSubtree}, the tip
 * selections built on it, and {@link PhylogenyMethods#removeNode}. The expected lists are written out; one check
 * deletes every node in turn and compares, for every tip left, the events met from the root down to it.
 */
public final class MergedBranchEventsTest {

    private static final String EV = "aptx:branch_event";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "MergedBranchEvents: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            return handDown() && deleteSubtree() && tipSelections() && removeNode() && everyDeletion();
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "unexpected exception: " + e );
        }
    }

    private static PhylogenyNode node( final String name, final double length, final PhylogenyNode... children ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.setDistanceToParent( length );
        for( final PhylogenyNode c : children ) {
            n.addAsChild( c );
        }
        return n;
    }

    private static PhylogenyNode add( final PhylogenyNode n, final String ref, final String value, final AppliesTo to ) {
        if ( n.getNodeData().getProperties() == null ) {
            n.getNodeData().setProperties( new PropertiesList() );
        }
        n.getNodeData().getProperties().addProperty( new Property( ref, value, "", "xsd:string", to ) );
        return n;
    }

    private static PhylogenyNode event( final PhylogenyNode n, final String value ) {
        return add( n, EV, value, AppliesTo.PARENT_BRANCH );
    }

    /**
     * r[nuc:C7T]( Y:1[nuc:G9A, node my:host=bat, my:event "gain of a gene" on the branch]( X:1[nuc:T5C, S:W34J](
     * A:1[nuc:A1G, node my:host=camel, nuc:C5T], B:1[nuc:C2T] ), C:2, T:0.5["123: A -> G"]( E:1[node my:host=human],
     * F:1[nuc:G4A], G:1 ) ), D:3[nuc:A8G] ) -- the joint fixture of Archaeopteryx.js's test/data/merge-branch-events.xml.
     */
    private static Phylogeny tree() {
        final PhylogenyNode a = node( "A", 1 );
        event( a, "nuc:A1G" );
        add( a, "my:host", "camel", AppliesTo.NODE );
        event( a, "nuc:C5T" );
        final PhylogenyNode x = node( "X", 1, a, event( node( "B", 1 ), "nuc:C2T" ) );
        event( x, "nuc:T5C" );
        event( x, "S:W34J" );
        x.getBranchData().addConfidence( new Confidence( 80, "bootstrap" ) );
        final PhylogenyNode t = node( "T", 0.5, add( node( "E", 1 ), "my:host", "human", AppliesTo.NODE ),
                                      event( node( "F", 1 ), "nuc:G4A" ), node( "G", 1 ) );
        event( t, "123: A -> G" );
        final PhylogenyNode y = node( "Y", 1, x, node( "C", 2 ), t );
        event( y, "nuc:G9A" );
        add( y, "my:host", "bat", AppliesTo.NODE );
        add( y, "my:event", "gain of a gene", AppliesTo.PARENT_BRANCH );
        final PhylogenyNode r = node( "r", 0, y, event( node( "D", 3 ), "nuc:A8G" ) );
        event( r, "nuc:C7T" );
        final Phylogeny p = new Phylogeny();
        p.setRoot( r );
        p.setRooted( true );
        p.externalNodesHaveChanged();
        return p;
    }

    /** A node's properties in their order, a branch property marked "^". */
    private static String list( final PhylogenyNode n ) {
        final StringBuilder sb = new StringBuilder();
        final PropertiesList pl = n.getNodeData().getProperties();
        if ( pl != null ) {
            for( final Property p : pl.getProperties() ) {
                sb.append( sb.length() > 0 ? " | " : "" ).append( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ? "^" : "" )
                        .append( p.getRef().equals( EV ) ? "" : p.getRef() + "=" ).append( p.getValue() );
            }
        }
        return sb.toString();
    }

    private static boolean is( final Phylogeny p, final String node, final String expected ) {
        final PhylogenyNode n = p.getNode( node );
        if ( !expected.equals( list( n ) ) ) {
            return fail( "node " + node + " should hold [" + expected + "], holds [" + list( n ) + "]" );
        }
        return true;
    }

    /** The rule itself: copies, the order, only events, and a child that receives nothing left as it was. */
    private static boolean handDown() {
        final PhylogenyNode removed = node( "P", 1 );
        add( removed, "x:dnds", "0.2", AppliesTo.PARENT_BRANCH );
        removed.getNodeData().getProperties()
                .addProperty( new Property( EV, "nuc:T5C", "x:unit", "xsd:token", AppliesTo.PARENT_BRANCH, "id_5" ) );
        add( removed, "my:host", "bat", AppliesTo.NODE );
        add( removed, EV, "node:N1N", AppliesTo.NODE ); // the ref on a NODE property: no branch event
        event( removed, "S:W34J" );
        final PhylogenyNode child = node( "X", 1 );
        event( child, "nuc:A1G" );
        add( child, "my:host", "camel", AppliesTo.NODE );
        add( child, "x:dnds", "1.4", AppliesTo.PARENT_BRANCH );
        event( child, "nuc:C5T" );
        MergedBranchEvents.handDown( removed, child );
        if ( !"my:host=camel | ^x:dnds=1.4 | ^nuc:T5C | ^S:W34J | ^nuc:A1G | ^nuc:C5T".equals( list( child ) ) ) {
            return fail( "others in order, then the received events, then the own: [" + list( child ) + "]" );
        }
        if ( !"^x:dnds=0.2 | ^nuc:T5C | my:host=bat | aptx:branch_event=node:N1N | ^S:W34J".replace( "aptx:branch_event=", "" )
                .equals( list( removed ) ) ) {
            return fail( "the removed node is left as it was: [" + list( removed ) + "]" );
        }
        final Property got = child.getNodeData().getProperties().getProperties().get( 2 );
        final Property given = removed.getNodeData().getProperties().getProperties().get( 1 );
        if ( ( got == given ) || !"x:unit".equals( got.getUnit() ) || !"xsd:token".equals( got.getDataType() )
                || !"id_5".equals( got.getIdRef() ) || ( got.getAppliesTo() != AppliesTo.PARENT_BRANCH ) ) {
            return fail( "a received event is a COPY with the same unit, datatype, id_ref and applies_to" );
        }
        // nothing to receive: the child's list is not reordered, not replaced
        final PhylogenyNode quiet = node( "Q", 1 );
        add( quiet, "x:dnds", "0.2", AppliesTo.PARENT_BRANCH );
        add( quiet, EV, "node:N1N", AppliesTo.NODE );
        final PhylogenyNode kept = node( "K", 1 );
        event( kept, "nuc:A1G" );
        add( kept, "my:host", "camel", AppliesTo.NODE );
        final PropertiesList before = kept.getNodeData().getProperties();
        MergedBranchEvents.handDown( quiet, kept );
        MergedBranchEvents.handDown( node( "none", 1 ), kept );
        MergedBranchEvents.handDown( null, kept );
        MergedBranchEvents.handDown( quiet, null );
        if ( ( kept.getNodeData().getProperties() != before ) || !"^nuc:A1G | my:host=camel".equals( list( kept ) ) ) {
            return fail( "a child that receives no event is left as it was: [" + list( kept ) + "]" );
        }
        // a child with no properties at all
        final PhylogenyNode bare = node( "bare", 1 );
        MergedBranchEvents.handDown( removed, bare );
        return "^nuc:T5C | ^S:W34J".equals( list( bare ) ) || fail( "a child without properties: [" + list( bare ) + "]" );
    }

    private static boolean deleteSubtree() {
        Phylogeny p = tree();
        p.deleteSubtree( p.getNode( "B" ), true ); // X goes, A takes over its branch
        if ( ( p.getNode( "A" ).getParent() != p.getNode( "Y" ) ) || ( p.getNode( "A" ).getDistanceToParent() != 2 ) ) {
            return fail( "precondition: B deleted, A should hang from Y with length 2" );
        }
        if ( !( is( p, "A", "my:host=camel | ^nuc:T5C | ^S:W34J | ^nuc:A1G | ^nuc:C5T" )
                && is( p, "Y", "^nuc:G9A | my:host=bat | ^my:event=gain of a gene" ) && is( p, "r", "^nuc:C7T" ) ) ) {
            return false;
        }
        if ( p.getNode( "A" ).getBranchData().isHasConfidences() ) {
            return fail( "support is not part of the rule: the child keeps its own (none), X's 80 goes with X" );
        }
        p = tree();
        p.deleteSubtree( p.getNode( "D" ), true ); // the root goes, Y is the root
        if ( p.getRoot() != p.getNode( "Y" ) ) {
            return fail( "precondition: D deleted, Y should be the root" );
        }
        if ( !( is( p, "Y", "my:host=bat | ^my:event=gain of a gene | ^nuc:C7T | ^nuc:G9A" ) && is( p, "X", "^nuc:T5C | ^S:W34J" ) ) ) {
            return false;
        }
        p = tree();
        p.deleteSubtree( p.getNode( "E" ), true ); // T keeps two children: nothing merges
        if ( !( is( p, "T", "^123: A -> G" ) && is( p, "F", "^nuc:G4A" ) && is( p, "G", "" ) ) ) {
            return false;
        }
        p = tree();
        p.deleteSubtree( p.getNode( "B" ), false ); // not collapsed: X stays with its one child and its events
        return is( p, "X", "^nuc:T5C | ^S:W34J" ) && is( p, "A", "^nuc:A1G | my:host=camel | ^nuc:C5T" );
    }

    /** The selections of tips, a chain of merges and the root among them. */
    private static boolean tipSelections() {
        Phylogeny p = tree();
        PhylogenyMethods.deleteExternalNodesNegativeSelection( new String[] { "B", "C", "E", "F", "G" }, p );
        // Y and X go: A = its other property, Y's events, X's, its own -- root to tip; Y's other branch property and
        // its node property go with Y
        if ( !( is( p, "A", "my:host=camel | ^nuc:G9A | ^nuc:T5C | ^S:W34J | ^nuc:A1G | ^nuc:C5T" ) && is( p, "D", "^nuc:A8G" )
                && is( p, "r", "^nuc:C7T" ) ) ) {
            return false;
        }
        p = tree();
        PhylogenyMethods.deleteExternalNodesPositiveSelection( new String[] { "A", "B" }, p );
        if ( p.getRoot() != p.getNode( "X" ) ) {
            return fail( "precondition: A and B kept, X should be the root" );
        }
        if ( !( is( p, "X", "^nuc:C7T | ^nuc:G9A | ^nuc:T5C | ^S:W34J" ) && is( p, "B", "^nuc:C2T" ) ) ) {
            return false;
        }
        p = tree();
        PhylogenyMethods.deleteExternalNodesNegativeSelection( new String[] { "A", "B", "C", "D", "G" }, p );
        return ( p.getRoot() == p.getNode( "T" ) ) && is( p, "T", "^nuc:C7T | ^nuc:G9A | ^123: A -> G" )
                && is( p, "E", "my:host=human" ) && is( p, "F", "^nuc:G4A" );
    }

    /** A node taken out with its children handed to its parent: EACH child gets its own copies. */
    private static boolean removeNode() {
        Phylogeny p = tree();
        PhylogenyMethods.removeNode( p.getNode( "X" ), p );
        if ( ( p.getNode( "A" ).getParent() != p.getNode( "Y" ) ) || ( p.getNode( "B" ).getParent() != p.getNode( "Y" ) ) ) {
            return fail( "precondition: X removed, A and B should hang from Y" );
        }
        if ( !( is( p, "A", "my:host=camel | ^nuc:T5C | ^S:W34J | ^nuc:A1G | ^nuc:C5T" ) && is( p, "B", "^nuc:T5C | ^S:W34J | ^nuc:C2T" )
                && is( p, "Y", "^nuc:G9A | my:host=bat | ^my:event=gain of a gene" ) ) ) {
            return false;
        }
        if ( p.getNode( "A" ).getNodeData().getProperties().getProperties().get( 1 ) == p.getNode( "B" ).getNodeData()
                .getProperties().getProperties().get( 0 ) ) {
            return fail( "each child should hold its OWN copy of the removed node's event" );
        }
        // a root with one child, removed
        p = tree();
        p.deleteSubtree( p.getNode( "D" ), false );
        if ( p.getRoot().getNumberOfDescendants() != 1 ) {
            return fail( "precondition: the root should be left with one child" );
        }
        PhylogenyMethods.removeNode( p.getRoot(), p );
        if ( !( ( p.getRoot() == p.getNode( "Y" ) ) && is( p, "Y", "my:host=bat | ^my:event=gain of a gene | ^nuc:C7T | ^nuc:G9A" ) ) ) {
            return false;
        }
        // a tip removed: nothing merges
        p = tree();
        PhylogenyMethods.removeNode( p.getNode( "B" ), p );
        return is( p, "X", "^nuc:T5C | ^S:W34J" ) && is( p, "A", "^nuc:A1G | my:host=camel | ^nuc:C5T" );
    }

    /** The branch events met from the root down to a tip, in that order. */
    private static String path( final PhylogenyNode tip ) {
        final List<String> l = new ArrayList<String>();
        for( PhylogenyNode n = tip; n != null; n = n.getParent() ) {
            final List<String> here = new ArrayList<String>();
            if ( n.getNodeData().getProperties() != null ) {
                for( final Property p : n.getNodeData().getProperties().getProperties() ) {
                    if ( EV.equals( p.getRef() ) && ( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ) ) {
                        here.add( p.getValue() );
                    }
                }
            }
            l.addAll( 0, here );
        }
        return l.toString();
    }

    /** Whatever is deleted: for every tip left, the events from the root down to it are the same list. */
    private static boolean everyDeletion() {
        final List<String> names = new ArrayList<String>();
        for( final PhylogenyNodeIterator it = tree().iteratorPreorder(); it.hasNext(); ) {
            names.add( it.next().getName() );
        }
        int merges = 0;
        for( final String name : names ) {
            for( int how = 0; how < 2; ++how ) {
                final Phylogeny before = tree();
                final Phylogeny p = tree();
                final PhylogenyNode n = p.getNode( name );
                if ( n.isRoot() ) {
                    continue;
                }
                final int nodes = p.getNodeCount();
                if ( how == 0 ) {
                    p.deleteSubtree( n, true );
                }
                else if ( n.isInternal() ) {
                    PhylogenyMethods.removeNode( n, p );
                }
                else {
                    continue;
                }
                p.clearHashIdToNodeMap();
                p.externalNodesHaveChanged();
                merges += ( how == 1 ) || ( p.getNodeCount() < ( nodes - n.getNumberOfExternalNodes() ) ) ? 1 : 0;
                for( final PhylogenyNode tip : p.getExternalNodes() ) {
                    if ( !path( before.getNode( tip.getName() ) ).equals( path( tip ) ) ) {
                        return fail( ( how == 0 ? "deleted " : "removed " ) + name + ": tip " + tip.getName() + " should meet "
                                + path( before.getNode( tip.getName() ) ) + " from the root down, meets " + path( tip ) );
                    }
                }
            }
        }
        if ( merges < 4 ) {
            return fail( "precondition: several deletions should merge a node into its child, " + merges + " did" );
        }
        return true;
    }

    private static boolean fail( final String message ) {
        System.out.println( "  [MergedBranchEventsTest] " + message );
        return false;
    }
}
