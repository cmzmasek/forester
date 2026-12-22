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
import java.util.Collections;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;

import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * Headless test of {@link RerootedBranchProperties}: after {@link Phylogeny#reRoot(PhylogenyNode, double)} a
 * property that describes a branch is on the node below THAT branch, as it was written (NOTHING is turned: an
 * event on a turned branch moves with its text unchanged -- the viewer refuses to re-root a tree with events), and
 * nothing else about a node's properties changes. The expected lists
 * are written out, rule by rule; one check re-roots at EVERY node and through midpoint and MAD rooting and
 * compares each event's branch by the tips it separates.
 */
public final class RerootedBranchPropertiesTest {

    private static final String EV = "aptx:branch_event";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "RerootedBranchProperties: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            return pathAndRemovedRoot() && rootMergeOtherRefs() && backAgain() && rootChildOfTwo() && rootOfThree()
                    && nothingToMove() && everyTargetAndEveryMethod();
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

    private static void add( final PhylogenyNode n, final String ref, final String value, final AppliesTo to ) {
        if ( n.getNodeData().getProperties() == null ) {
            n.getNodeData().setProperties( new PropertiesList() );
        }
        n.getNodeData().getProperties().addProperty( new Property( ref, value, "", "xsd:string", to ) );
    }

    private static void event( final PhylogenyNode n, final String value ) {
        add( n, EV, value, AppliesTo.PARENT_BRANCH );
    }

    private static Phylogeny tree( final PhylogenyNode root ) {
        final Phylogeny p = new Phylogeny();
        p.setRoot( root );
        p.setRooted( true );
        p.externalNodesHaveChanged();
        return p;
    }

    /** ((A,B)ab,(C,(D,E)de)cde)r, with events on a root child, along a path, on a tip and on the root. */
    private static Phylogeny two() {
        final PhylogenyNode a = node( "A", 1 );
        final PhylogenyNode b = node( "B", 1 );
        final PhylogenyNode ab = node( "ab", 2, a, b );
        final PhylogenyNode d = node( "D", 1 );
        final PhylogenyNode e = node( "E", 1 );
        final PhylogenyNode de = node( "de", 1, d, e );
        final PhylogenyNode c = node( "C", 1 );
        final PhylogenyNode cde = node( "cde", 2, c, de );
        final PhylogenyNode r = node( "r", 0, ab, cde );
        event( a, "A1G" );
        event( ab, "C2T" );
        add( ab, "x:keep", "kept", AppliesTo.NODE );
        add( cde, "x:first", "one", AppliesTo.NODE );
        event( cde, "S:W3J" );
        add( cde, "x:second", "two", AppliesTo.NODE );
        event( cde, "S:del4-5" );
        add( cde, "x:rate", "S:A9G", AppliesTo.PARENT_BRANCH ); // on the branch, another ref
        event( cde, "A33R" ); // a second kind of event text
        de.getNodeData().setProperties( new PropertiesList() );
        de.getNodeData().getProperties()
                .addProperty( new Property( EV, "7: A -> G", "x:unit", "xsd:token", AppliesTo.PARENT_BRANCH, "id_7" ) );
        event( d, "T8C" );
        add( r, "x:rootnote", "R1R", AppliesTo.PARENT_BRANCH );
        add( r, "x:rootdata", "stays", AppliesTo.NODE );
        return tree( r );
    }

    /** A node's properties as "ref=value" in their order, a branch property marked with a "^". */
    private static String props( final PhylogenyNode n ) {
        final StringBuilder sb = new StringBuilder();
        if ( n.getNodeData().getProperties() != null ) {
            for( final Property p : n.getNodeData().getProperties().getProperties() ) {
                if ( sb.length() > 0 ) {
                    sb.append( " | " );
                }
                sb.append( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ? "^" : "" ).append( p.getRef() ).append( "=" )
                        .append( p.getValue() );
            }
        }
        return sb.toString();
    }

    private static boolean is( final Phylogeny p, final String node, final String expected ) {
        final String got = props( p.getNode( node ) );
        if ( !expected.equals( got ) ) {
            return fail( "node " + node + " should hold [" + expected + "], holds [" + got + "]" );
        }
        return true;
    }

    private static boolean rootIs( final Phylogeny p, final String expected ) {
        final String got = props( p.getRoot() );
        if ( !expected.equals( got ) ) {
            return fail( "the root should hold [" + expected + "], holds [" + got + "]" );
        }
        return true;
    }

    /** Re-rooting on a tip's branch two levels down: the path turns, the two-child old root goes. */
    private static boolean pathAndRemovedRoot() {
        final Phylogeny p = two();
        p.reRoot( p.getNode( "D" ) );
        if ( ( p.getNode( "ab" ).getParent() != p.getNode( "cde" ) ) || ( p.getNode( "cde" ).getParent() != p.getNode( "de" ) )
                || ( p.getNode( "de" ).getParent() != p.getRoot() ) || ( p.getNode( "D" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on D's branch, ab should hang from cde, cde from de" );
        }
        // a moved event is the same property in everything
        final Property turned = p.getNode( "cde" ).getNodeData().getProperties().getProperties( EV ).get( 0 );
        if ( !"x:unit".equals( turned.getUnit() ) || !"xsd:token".equals( turned.getDataType() )
                || !"id_7".equals( turned.getIdRef() ) || ( turned.getAppliesTo() != AppliesTo.PARENT_BRANCH ) ) {
            return fail( "a moved event keeps its unit, datatype, id_ref and applies_to" );
        }
        // a copy of a tree (an undo snapshot) shares its property objects with the original: it must not change
        final Phylogeny original = two();
        final Phylogeny copy = original.copy();
        copy.reRoot( copy.getNode( "D" ) );
        if ( !is( original, "de", "^" + EV + "=7: A -> G" ) || !is( original, "cde",
                "x:first=one | ^" + EV + "=S:W3J | x:second=two | ^" + EV + "=S:del4-5 | ^x:rate=S:A9G | ^" + EV + "=A33R" )
                || !is( copy, "cde", "x:first=one | x:second=two | ^" + EV + "=7: A -> G" ) ) {
            return fail( "re-rooting a copy must leave the tree it was copied from as it was" );
        }
        return is( p, "D", "^" + EV + "=T8C" ) // the branch that received the root: stays, not copied
                && is( p, "de", "" ) // gave its own to cde, received nothing from D
                && is( p, "cde", "x:first=one | x:second=two | ^" + EV + "=7: A -> G" ) // others in order, then de's, as written
                // the other child of the removed root: its other property, then cde's value under a ref it has
                // none of, then cde's events as they were written, then its own
                && is( p, "ab", "x:keep=kept | ^x:rate=S:A9G | ^" + EV + "=S:W3J | ^" + EV + "=S:del4-5 | ^" + EV + "=A33R | ^" + EV + "=C2T" )
                && is( p, "A", "^" + EV + "=A1G" ) && is( p, "B", "" ) && is( p, "C", "" ) && is( p, "E", "" )
                && rootIs( p, "^x:rootnote=R1R" ); // the old root's own, to the new root, unchanged
    }

    /** At a removed two-child root only branch EVENTS are merged: a per-branch value under another ref would be
     *  stated twice, so the child below keeps its own and takes the upper one's only for a ref it has none of. */
    private static boolean rootMergeOtherRefs() {
        PhylogenyNode u = node( "U", 1, node( "T1", 1 ), node( "T2", 1 ) );
        PhylogenyNode l = node( "L", 1, node( "T3", 1 ), node( "T4", 1 ) );
        event( u, "nuc:A1G" );
        add( u, "x:dnds", "0.2", AppliesTo.PARENT_BRANCH );
        event( u, "nuc:G1T" );
        add( u, "x:note", "from above", AppliesTo.PARENT_BRANCH );
        event( l, "nuc:C9T" );
        add( l, "my:host", "bat", AppliesTo.NODE );
        add( l, "x:dnds", "1.4", AppliesTo.PARENT_BRANCH );
        event( l, "nuc:T9A" );
        Phylogeny p = tree( node( "r", 0, u, l ) );
        p.reRoot( p.getNode( "T1" ) );
        if ( ( p.getNode( "L" ).getParent() != p.getNode( "U" ) ) || ( p.getNode( "U" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on T1's branch, L should hang from U, the old root gone" );
        }
        if ( !( is( p, "L", "my:host=bat | ^x:dnds=1.4 | ^x:note=from above | ^" + EV + "=nuc:A1G | ^" + EV + "=nuc:G1T | ^" + EV
                + "=nuc:C9T | ^" + EV + "=nuc:T9A" ) && is( p, "U", "" ) ) ) {
            return false;
        }
        // a NODE property of the same ref on the child below does not stand in the way
        u = node( "U", 1, node( "T1", 1 ), node( "T2", 1 ) );
        l = node( "L", 1, node( "T3", 1 ), node( "T4", 1 ) );
        add( u, "my:host", "on the branch", AppliesTo.PARENT_BRANCH );
        add( l, "my:host", "bat", AppliesTo.NODE );
        p = tree( node( "r", 0, u, l ) );
        p.reRoot( p.getNode( "T1" ) );
        return is( p, "L", "my:host=bat | ^my:host=on the branch" ) && is( p, "U", "" );
    }

    /** ...and re-rooted again on the branch that held the root: every event reads as at the start, on its branch
     *  (the events of the root's two branches now all on the one half that is entered from the root). */
    private static boolean backAgain() {
        final Phylogeny p = two();
        p.reRoot( p.getNode( "D" ) );
        p.reRoot( p.getNode( "ab" ) );
        if ( ( p.getNode( "ab" ).getParent() != p.getRoot() ) || ( p.getNode( "cde" ).getParent() != p.getRoot() )
                || ( p.getNode( "de" ).getParent() != p.getNode( "cde" ) ) ) {
            return fail( "precondition: back on the first root's branch" );
        }
        return is( p, "de", "^" + EV + "=7: A -> G" ) && is( p, "D", "^" + EV + "=T8C" )
                && is( p, "cde", "x:first=one | x:second=two" )
                && is( p, "ab", "x:keep=kept | ^x:rate=S:A9G | ^" + EV + "=S:W3J | ^" + EV + "=S:del4-5 | ^" + EV + "=A33R | ^" + EV + "=C2T" )
                && is( p, "A", "^" + EV + "=A1G" ) && rootIs( p, "^x:rootnote=R1R" );
    }

    /** A target that is one of a root's TWO children: the root stays, and so does every list, object for object. */
    private static boolean rootChildOfTwo() {
        final Phylogeny p = two();
        final PhylogenyNode root = p.getRoot();
        final List<Property> before = new ArrayList<Property>( p.getNode( "cde" ).getNodeData().getProperties().getProperties() );
        p.reRoot( p.getNode( "cde" ), 0.5 );
        if ( p.getRoot() != root ) {
            return fail( "precondition: a target under a two-child root keeps the root" );
        }
        final List<Property> after = p.getNode( "cde" ).getNodeData().getProperties().getProperties();
        if ( before.size() != after.size() ) {
            return fail( "a branch that kept its direction keeps its properties" );
        }
        for( int i = 0; i < before.size(); ++i ) {
            if ( before.get( i ) != after.get( i ) ) {
                return fail( "a branch that kept its direction keeps its properties untouched, in their order" );
            }
        }
        return is( p, "ab", "^" + EV + "=C2T | x:keep=kept" ) && is( p, "de", "^" + EV + "=7: A -> G" )
                && rootIs( p, "^x:rootnote=R1R | x:rootdata=stays" );
    }

    /** (A,B,(C,D)cd)r: a root of three children stays in the tree as an inner node. */
    private static Phylogeny three() {
        final PhylogenyNode a = node( "A", 1 );
        final PhylogenyNode b = node( "B", 1 );
        final PhylogenyNode c = node( "C", 1 );
        final PhylogenyNode d = node( "D", 1 );
        final PhylogenyNode cd = node( "cd", 2, c, d );
        final PhylogenyNode r = node( "r", 0, a, b, cd );
        event( a, "A1G" );
        event( cd, "S:W3J" );
        event( c, "C2T" );
        add( r, "x:rootnote", "R1R", AppliesTo.PARENT_BRANCH );
        add( r, "x:rootdata", "stays", AppliesTo.NODE );
        return tree( r );
    }

    private static boolean rootOfThree() {
        // below a child of the root: cd's branch turns and its event goes, as written, to the old root, which stays
        Phylogeny p = three();
        p.reRoot( p.getNode( "C" ) );
        if ( ( p.getNode( "r" ).getParent() != p.getNode( "cd" ) ) || ( p.getNode( "cd" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on C's branch, the old root should hang from cd" );
        }
        if ( !( is( p, "C", "^" + EV + "=C2T" ) && is( p, "cd", "" ) && is( p, "r", "x:rootdata=stays | ^" + EV + "=S:W3J" )
                && is( p, "A", "^" + EV + "=A1G" ) && rootIs( p, "^x:rootnote=R1R" ) ) ) {
            return false;
        }
        // on a child of the root: a new root above the target and the old root; nothing turns
        p = three();
        p.reRoot( p.getNode( "A" ) );
        if ( ( p.getNode( "r" ).getParent() != p.getRoot() ) || ( p.getNode( "A" ).getParent() != p.getRoot() )
                || ( p.getNode( "r" ) == p.getRoot() ) ) {
            return fail( "precondition: re-rooted on A's branch, A and the old root should hang from a new root" );
        }
        return is( p, "A", "^" + EV + "=A1G" ) && is( p, "r", "x:rootdata=stays" ) && is( p, "cd", "^" + EV + "=S:W3J" )
                && is( p, "C", "^" + EV + "=C2T" ) && rootIs( p, "^x:rootnote=R1R" );
    }

    /** A tree with no branch property: no node gains a property list, node properties stay where they are. */
    private static boolean nothingToMove() {
        final PhylogenyNode a = node( "A", 1 );
        final PhylogenyNode b = node( "B", 1 );
        final PhylogenyNode c = node( "C", 1 );
        final PhylogenyNode bc = node( "bc", 1, b, c );
        final PhylogenyNode r = node( "r", 0, a, bc );
        add( bc, "x:data", "v", AppliesTo.NODE );
        final Phylogeny p = tree( r );
        p.reRoot( p.getNode( "B" ) );
        for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( ( n != p.getNode( "bc" ) ) && ( n.getNodeData().getProperties() != null ) ) {
                return fail( "a node with nothing to hold should have been given no property list: " + n.getName() );
            }
        }
        return is( p, "bc", "x:data=v" );
    }

    /** The event, written from the lower letter, and the tips its branch cuts off from tip A. */
    private static List<String> placements( final Phylogeny p, final Set<String> all ) {
        final List<String> l = new ArrayList<String>();
        for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.getNodeData().getProperties() == null ) {
                continue;
            }
            for( final Property pr : n.getNodeData().getProperties().getProperties() ) {
                if ( pr.getAppliesTo() != AppliesTo.PARENT_BRANCH ) {
                    continue;
                }
                if ( n.isRoot() ) {
                    l.add( pr.getValue() + " @ root" );
                    continue;
                }
                Set<String> side = new TreeSet<String>();
                for( final PhylogenyNode t : n.getAllExternalDescendants() ) {
                    side.add( t.getName() );
                }
                if ( side.contains( "A" ) ) {
                    final Set<String> other = new TreeSet<String>( all );
                    other.removeAll( side );
                    side = other;
                }
                l.add( pr.getValue() + " @ " + side );
            }
        }
        Collections.sort( l );
        return l;
    }

    /** Whatever the target, and through midpoint and MAD rooting too, each event stays on the branch separating
     *  the same tips, its text as written. */
    private static boolean everyTargetAndEveryMethod() {
        for( int which = 0; which < 2; ++which ) {
            final Phylogeny start = which == 0 ? two() : three();
            final Set<String> all = new TreeSet<String>();
            for( final PhylogenyNode t : start.getExternalNodes() ) {
                all.add( t.getName() );
            }
            final List<String> before = placements( start, all );
            if ( before.size() < 4 ) {
                return fail( "precondition: the fixture should hold several branch properties" );
            }
            int moved_a_branch = 0;
            for( int i = 0; i < start.getNodeCount(); ++i ) {
                final Phylogeny p = which == 0 ? two() : three();
                final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
                for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
                    nodes.add( it.next() );
                }
                final PhylogenyNode target = nodes.get( i );
                if ( ( target.getParent() != null ) && ( target.getParent().getParent() != null ) ) {
                    ++moved_a_branch; // two levels down or more: the branch above its parent turns
                }
                p.reRoot( target );
                p.externalNodesHaveChanged();
                p.recalculateNumberOfExternalDescendants( true );
                final List<String> after = placements( p, all );
                if ( !before.equals( after ) ) {
                    return fail( "re-rooted at " + target.getName() + ": the events should be on the same branches.\n  before "
                            + before + "\n  after  " + after );
                }
            }
            if ( moved_a_branch < 1 ) {
                return fail( "precondition: some re-rooting should turn a branch" );
            }
            for( int method = 0; method < 2; ++method ) {
                final Phylogeny p = which == 0 ? two() : three();
                p.getNode( "D" ).setDistanceToParent( 30 ); // the midpoint and the MAD root then lie on D's branch
                final PhylogenyNode old_root = p.getRoot();
                if ( method == 0 ) {
                    PhylogenyMethods.midpointRoot( p );
                }
                else {
                    PhylogenyMethods.madRoot( p );
                }
                p.externalNodesHaveChanged();
                p.recalculateNumberOfExternalDescendants( true );
                if ( ( p.getRoot() == old_root ) || ( p.getNode( "D" ).getParent() != p.getRoot() ) ) {
                    return fail( "precondition: " + ( method == 0 ? "midpoint" : "MAD" ) + " rooting should root on D's branch" );
                }
                final List<String> after = placements( p, all );
                if ( !before.equals( after ) ) {
                    return fail( ( method == 0 ? "midpoint" : "MAD" ) + " rooting: the events should be on the same branches.\n  before "
                            + before + "\n  after  " + after );
                }
            }
        }
        return true;
    }

    private static boolean fail( final String message ) {
        System.out.println( "  [RerootedBranchPropertiesTest] " + message );
        return false;
    }
}
