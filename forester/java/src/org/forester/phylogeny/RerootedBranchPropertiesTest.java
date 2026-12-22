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
 * property that describes a branch is on the node below THAT branch, a branch event is read from the branch's
 * other end where its direction turned, and nothing else about a node's properties changes. The expected lists
 * are written out, rule by rule; one check re-roots at EVERY node and through midpoint and MAD rooting and
 * compares each event's branch by the tips it separates.
 */
public final class RerootedBranchPropertiesTest {

    private static final String EV = RerootedBranchProperties.BRANCH_EVENT_REF;

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "RerootedBranchProperties: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            return turnedTexts() && pathAndRemovedRoot() && backAgain() && rootChildOfTwo() && rootOfThree()
                    && nothingToMove() && everyTargetAndEveryMethod();
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "unexpected exception: " + e );
        }
    }

    /** The two forms that are turned, and what is not. */
    private static boolean turnedTexts() {
        final String[][] turned = { { "S:W34J", "S:J34W" }, { "nuc:A123G", "nuc:G123A" }, { "S:Y409-", "S:-409Y" },
                { "S:-69H", "S:H69-" }, { "ORF1a:T265I", "ORF1a:I265T" }, { "N:Q9*", "N:*9Q" }, { "nuc:a1g", "nuc:g1a" },
                { "S:A123A", "S:A123A" }, { "S:T:W34J", "S:T:J34W" }, { "ORF1ab:nsp3:A123G", "ORF1ab:nsp3:G123A" },
                { "NUC:a5t", "NUC:t5a" }, { "PB1-F2:N66S", "PB1-F2:S66N" }, { "A33R:K5R", "A33R:R5K" },
                { "E6-AP:A1G", "E6-AP:G1A" }, { "gp41.1:A1G", "gp41.1:G1A" }, { "ORF_1:A1G", "ORF_1:G1A" }, { "  S:W34J\n   ", "S:J34W" }, { "123: A -> G", "123: G -> A" },
                { "7: AC -> -", "7: - -> AC" }, { " 7: A -> G ", "7: G -> A" } };
        for( final String[] t : turned ) {
            if ( !t[ 1 ].equals( RerootedBranchProperties.turned( t[ 0 ] ) ) ) {
                return fail( "\"" + t[ 0 ] + "\" should turn into \"" + t[ 1 ] + "\", got "
                        + RerootedBranchProperties.turned( t[ 0 ] ) );
            }
        }
        // a bare value is not turned: nothing says whether "A33R" is a mutation or the gene of that name
        final String[] not = { null, "", "   ", "A123G", "a1g", "A123A", "A33R", ":W34J", "S::W34J", "::W34J", "S:T :W34J",
                "S:T: W34J", "S:del69-70", "S:W34J,S:Y409-", "S:W34J S:Y409-", "S:W34J;S:Y409-", "S:W34J|S:Y409-", "S:W34J, S:Y409-", "Y409-", "S:W34J/S:Y409-", "S:W34J+S:Y409-",
                "S:W34J&S:Y409-", "S:W34J.N:A1G", "S:W34J-N:A1G", "S:Y409-.N:A1G", "(S:W34J", "S/T:W34J", "S,T:W34J", "W34", "34J", "S:",
                "S:W-34J", "S:WW34J", "S:W34JJ", "S :W34J", "123", "123: A->G", "123:A -> G",
                "x: A -> G", "123: A -> G -> T", "123: A B -> G", "duplication", "W34J!" };
        for( final String n : not ) {
            if ( RerootedBranchProperties.turned( n ) != null ) {
                return fail( "\"" + n + "\" is no single event and must not be turned, got "
                        + RerootedBranchProperties.turned( n ) );
            }
        }
        return true;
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
        add( cde, "x:rate", "S:A9G", AppliesTo.PARENT_BRANCH ); // on the branch, but no event: never turned
        event( cde, "A33R" ); // an event without a prefix: it may be a name, and is never turned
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
        // a turned event is still the same property in everything but its text
        final Property turned = p.getNode( "cde" ).getNodeData().getProperties().getProperties( EV ).get( 0 );
        if ( !"x:unit".equals( turned.getUnit() ) || !"xsd:token".equals( turned.getDataType() )
                || !"id_7".equals( turned.getIdRef() ) || ( turned.getAppliesTo() != AppliesTo.PARENT_BRANCH ) ) {
            return fail( "a turned event keeps its unit, datatype, id_ref and applies_to" );
        }
        // ...and a new object: a copy of a tree (an undo snapshot) shares its property objects with the original
        final Phylogeny original = two();
        final Phylogeny copy = original.copy();
        copy.reRoot( copy.getNode( "D" ) );
        if ( !is( original, "de", "^" + EV + "=7: A -> G" ) || !is( original, "cde",
                "x:first=one | ^" + EV + "=S:W3J | x:second=two | ^" + EV + "=S:del4-5 | ^x:rate=S:A9G | ^" + EV + "=A33R" )
                || !is( copy, "cde", "x:first=one | x:second=two | ^" + EV + "=7: G -> A" ) ) {
            return fail( "re-rooting a copy must leave the tree it was copied from as it was" );
        }
        return is( p, "D", "^" + EV + "=T8C" ) // the branch that received the root: stays, not copied
                && is( p, "de", "" ) // gave its own to cde, received nothing from D
                && is( p, "cde", "x:first=one | x:second=two | ^" + EV + "=7: G -> A" ) // others in order, then de's, turned
                // the other child of the removed root: its other property, then cde's turned (the non-event and the
                // text that is no single event as they were), then its own
                && is( p, "ab", "x:keep=kept | ^" + EV + "=S:J3W | ^" + EV + "=S:del4-5 | ^x:rate=S:A9G | ^" + EV + "=A33R | ^" + EV + "=C2T" )
                && is( p, "A", "^" + EV + "=A1G" ) && is( p, "B", "" ) && is( p, "C", "" ) && is( p, "E", "" )
                && rootIs( p, "^x:rootnote=R1R" ); // the old root's own, to the new root, unchanged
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
                && is( p, "ab", "x:keep=kept | ^" + EV + "=S:J3W | ^" + EV + "=S:del4-5 | ^x:rate=S:A9G | ^" + EV + "=A33R | ^" + EV + "=C2T" )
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
        // below a child of the root: cd's branch turns and its event goes, turned, to the old root, which stays
        Phylogeny p = three();
        p.reRoot( p.getNode( "C" ) );
        if ( ( p.getNode( "r" ).getParent() != p.getNode( "cd" ) ) || ( p.getNode( "cd" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on C's branch, the old root should hang from cd" );
        }
        if ( !( is( p, "C", "^" + EV + "=C2T" ) && is( p, "cd", "" ) && is( p, "r", "x:rootdata=stays | ^" + EV + "=S:J3W" )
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
                final String turned = RerootedBranchProperties.turned( pr.getValue() );
                final String text = ( EV.equals( pr.getRef() ) && ( turned != null ) && ( turned.compareTo( pr.getValue() ) < 0 ) )
                        ? turned : pr.getValue();
                l.add( text + " @ " + side );
            }
        }
        Collections.sort( l );
        return l;
    }

    /** Whatever the target, and through midpoint and MAD rooting too, each event stays on the branch separating
     *  the same tips; an event's direction agrees with which end of its branch is nearer the root. */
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
