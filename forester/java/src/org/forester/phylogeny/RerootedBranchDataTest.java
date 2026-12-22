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

import java.awt.Color;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;

import org.forester.phylogeny.data.BranchColor;
import org.forester.phylogeny.data.BranchData;
import org.forester.phylogeny.data.BranchWidth;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;

/**
 * Headless test that {@link Phylogeny#reRoot(PhylogenyNode, double)} leaves no STALE branch data: on the path
 * between the new root and the old one a node takes the support, colour and width of the branch it is now under,
 * and NONE where that branch had none (it used to keep those of its old branch, so a support value appeared on a
 * branch that never had one). The expected values are written out; one check re-roots at every node and compares
 * each branch's support by the tips the branch separates. Every check runs twice: on the tree as built, and as the
 * window re-roots (every node asked for its branch data first, so each holds at least an empty object).
 */
public final class RerootedBranchDataTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "RerootedBranchData: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            for( int round = 0; round < 2; ++round ) {
                // the second round as the WINDOW re-roots: it asks every node for its branch data first, which
                // leaves an EMPTY object on each node that had none
                _as_the_window = round == 1;
                if ( !( sparse() && dense() && rootOfThree() && rootChildrenDiffer() && everyTarget() ) ) {
                    return fail( "(round " + ( _as_the_window ? "as the window re-roots" : "as built" ) + ")" );
                }
            }
            return true;
        }
        catch ( final Exception e ) {
            e.printStackTrace();
            return fail( "unexpected exception: " + e );
        }
    }

    private static PhylogenyNode node( final String name, final PhylogenyNode... children ) {
        final PhylogenyNode n = new PhylogenyNode();
        n.setName( name );
        n.setDistanceToParent( 1 );
        for( final PhylogenyNode c : children ) {
            n.addAsChild( c );
        }
        return n;
    }

    /** ((A,B)ab,(C,(D,E)de)cde)r */
    private static Phylogeny two() {
        final PhylogenyNode r = node( "r", node( "ab", node( "A" ), node( "B" ) ),
                                      node( "cde", node( "C" ), node( "de", node( "D" ), node( "E" ) ) ) );
        return tree( r );
    }

    /** (A,B,(C,D)cd)r */
    private static Phylogeny three() {
        return tree( node( "r", node( "A" ), node( "B" ), node( "cd", node( "C" ), node( "D" ) ) ) );
    }

    private static boolean _as_the_window;

    private static void reRoot( final Phylogeny p, final PhylogenyNode target ) {
        if ( _as_the_window ) {
            PhylogenyMethods.removeMadConfidences( p );
            if ( p.getRoot().getBranchDataDirectly() == null ) {
                throw new IllegalStateException( "precondition: every node should hold a branch data object now" );
            }
        }
        p.reRoot( target );
    }

    private static Phylogeny tree( final PhylogenyNode root ) {
        final Phylogeny p = new Phylogeny();
        p.setRoot( root );
        p.setRooted( true );
        p.externalNodesHaveChanged();
        return p;
    }

    private static void support( final Phylogeny p, final String node, final double value ) {
        p.getNode( node ).getBranchData().addConfidence( new Confidence( value, "bootstrap" ) );
    }

    /** A node's branch data as text: "-" for none, else support, colour and width as far as there are any. */
    private static String data( final PhylogenyNode n ) {
        final BranchData d = n.getBranchDataDirectly();
        if ( d == null ) {
            return "-";
        }
        final StringBuilder sb = new StringBuilder();
        for( final Confidence c : d.getConfidences() ) {
            sb.append( "s" ).append( ( int ) c.getValue() );
        }
        if ( d.getBranchColor() != null ) {
            sb.append( "c" ).append( Integer.toHexString( d.getBranchColor().getValue().getRGB() & 0xffffff ) );
        }
        if ( d.getBranchWidth() != null ) {
            sb.append( "w" ).append( ( int ) d.getBranchWidth().getValue() );
        }
        return sb.length() == 0 ? "-" : sb.toString();
    }

    private static boolean is( final Phylogeny p, final String node, final String expected ) {
        final String got = data( p.getNode( node ) );
        if ( !expected.equals( got ) ) {
            return fail( "node " + node + " should have branch data [" + expected + "], has [" + got + "]" );
        }
        return true;
    }

    /** Support, colour and width on ONE branch of the path, none on its neighbours: nothing may stay behind. */
    private static boolean sparse() {
        final Phylogeny p = two();
        support( p, "cde", 80 );
        p.getNode( "cde" ).getBranchData().setBranchColor( new BranchColor( new Color( 0x112233 ) ) );
        p.getNode( "cde" ).getBranchData().setBranchWidth( new BranchWidth( 3 ) );
        reRoot( p, p.getNode( "D" ) );
        if ( ( p.getNode( "ab" ).getParent() != p.getNode( "cde" ) ) || ( p.getNode( "cde" ).getParent() != p.getNode( "de" ) )
                || ( p.getNode( "de" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on D's branch, ab should hang from cde, cde from de" );
        }
        return is( p, "D", "-" ) && is( p, "de", "-" ) // the two halves of D's branch, which had none
                && is( p, "cde", "-" ) // now under the branch that was de's, which had none
                && is( p, "ab", "s80c112233w3" ) // the two branches at the old root are one: it carries theirs
                && is( p, "A", "-" ) && is( p, "C", "-" ) && is( p, "E", "-" ) && ( data( p.getRoot() ).equals( "-" )
                        || fail( "the new root has no branch: " + data( p.getRoot() ) ) );
    }

    /** Support on every branch of the path: each moves one node along; the target's is on both halves. */
    private static boolean dense() {
        final Phylogeny p = two();
        support( p, "D", 60 );
        support( p, "de", 70 );
        support( p, "cde", 80 );
        support( p, "ab", 80 );
        support( p, "E", 40 );
        reRoot( p, p.getNode( "D" ) );
        if ( !( is( p, "D", "s60" ) && is( p, "de", "s60" ) && is( p, "cde", "s70" ) && is( p, "ab", "s80" )
                && is( p, "E", "s40" ) && is( p, "C", "-" ) ) ) {
            return false;
        }
        // the halves hold their OWN copy: a change to one must not reach the other
        p.getNode( "D" ).getBranchData().getConfidence( 0 ).setValue( 5 );
        return is( p, "de", "s60" );
    }

    /** A root of three stays in the tree: it takes the data of the branch it is now under, or none. */
    private static boolean rootOfThree() {
        Phylogeny p = three();
        support( p, "cd", 80 );
        support( p, "r", 99 ); // a root has no branch; what a file gave it must not surface on a real branch
        reRoot( p, p.getNode( "C" ) );
        if ( ( p.getNode( "r" ).getParent() != p.getNode( "cd" ) ) || ( p.getNode( "cd" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on C's branch, the old root should hang from cd" );
        }
        if ( !( is( p, "C", "-" ) && is( p, "cd", "-" ) && is( p, "r", "s80" ) && is( p, "A", "-" ) ) ) {
            return false;
        }
        p = three();
        support( p, "r", 99 );
        reRoot( p, p.getNode( "A" ) );
        if ( ( p.getNode( "r" ).getParent() != p.getRoot() ) || ( p.getNode( "r" ) == p.getRoot() ) ) {
            return fail( "precondition: re-rooted on A's branch, the old root should hang from a new root" );
        }
        if ( !( is( p, "A", "-" ) && is( p, "r", "-" ) ) ) {
            return false;
        }
        p = three();
        support( p, "A", 55 );
        reRoot( p, p.getNode( "A" ) );
        return is( p, "A", "s55" ) && is( p, "r", "s55" );
    }

    /** The two branches at a removed root become one, on the child that was NOT on the path: it carries the
     *  path side's data where that has some, and keeps its OWN where the path side has none. */
    private static boolean rootChildrenDiffer() {
        Phylogeny p = two();
        support( p, "cde", 30 );
        reRoot( p, p.getNode( "A" ) );
        if ( ( p.getNode( "cde" ).getParent() != p.getNode( "ab" ) ) || ( p.getNode( "ab" ).getParent() != p.getRoot() ) ) {
            return fail( "precondition: re-rooted on A's branch, cde should hang from ab" );
        }
        if ( !( is( p, "cde", "s30" ) && is( p, "ab", "-" ) && is( p, "A", "-" ) && is( p, "B", "-" ) ) ) {
            return false;
        }
        p = two();
        support( p, "cde", 30 );
        p.getNode( "cde" ).getBranchData().setBranchWidth( new BranchWidth( 3 ) );
        reRoot( p, p.getNode( "B" ) );
        if ( !( is( p, "cde", "s30w3" ) && is( p, "ab", "-" ) ) ) {
            return false;
        }
        p = two();
        support( p, "ab", 80 );
        reRoot( p, p.getNode( "A" ) );
        if ( !( is( p, "cde", "s80" ) && is( p, "ab", "-" ) ) ) {
            return false;
        }
        p = two();
        support( p, "ab", 80 );
        support( p, "cde", 30 );
        reRoot( p, p.getNode( "A" ) );
        if ( !( is( p, "cde", "s80" ) && is( p, "ab", "-" ) ) ) { // the path side's wins, the other's is dropped
            return false;
        }
        p = two();
        support( p, "cde", 30 );
        reRoot( p, p.getNode( "de" ) ); // the new root on the old root's own child: cde's branch and ab's are one
        if ( !( is( p, "ab", "s30" ) && is( p, "cde", "-" ) && is( p, "de", "-" ) ) ) {
            return false;
        }
        // a target further down: the old root is handed the path's data through the loop, an empty object included
        p = two();
        support( p, "ab", 30 );
        reRoot( p, p.getNode( "D" ) );
        if ( !( is( p, "ab", "s30" ) && is( p, "cde", "-" ) && is( p, "de", "-" ) && is( p, "D", "-" ) ) ) {
            return false;
        }
        // a colour alone, and a width alone, are data too
        p = two();
        support( p, "cde", 30 );
        p.getNode( "ab" ).getBranchData().setBranchColor( new BranchColor( new Color( 0x112233 ) ) );
        reRoot( p, p.getNode( "A" ) );
        if ( !is( p, "cde", "c112233" ) ) {
            return false;
        }
        p = two();
        support( p, "cde", 30 );
        p.getNode( "ab" ).getBranchData().setBranchWidth( new BranchWidth( 3 ) );
        reRoot( p, p.getNode( "A" ) );
        return is( p, "cde", "w3" );
    }

    /** Each branch's support, by the tips the branch cuts off from tip A; a branch stated twice (the root's two
     *  halves) must agree with itself. Null when it does not. */
    private static Map<String, String> bySplit( final Phylogeny p, final Set<String> all ) {
        final Map<String, String> m = new TreeMap<String, String>();
        for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode n = it.next();
            if ( n.isRoot() ) {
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
            final String old = m.put( side.toString(), data( n ) );
            if ( ( old != null ) && !old.equals( data( n ) ) ) {
                return null;
            }
        }
        return m;
    }

    /** Whatever the target: every branch has the support it had, branches without any included. Supports are
     *  given to every second branch, the root's two branches alike (one branch, stated twice). */
    private static boolean everyTarget() {
        for( int which = 0; which < 3; ++which ) {
            final Set<String> all = new TreeSet<String>();
            Map<String, String> before = null;
            final int count = ( which == 2 ? three() : two() ).getNodeCount();
            int with = 0;
            for( int i = -1; i < count; ++i ) {
                final Phylogeny p = which == 2 ? three() : two();
                final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
                for( final PhylogenyNodeIterator it = p.iteratorPreorder(); it.hasNext(); ) {
                    nodes.add( it.next() );
                }
                if ( which == 0 ) {
                    support( p, "ab", 80 );
                    support( p, "cde", 80 );
                    support( p, "D", 60 );
                    support( p, "C", 30 );
                }
                else if ( which == 1 ) {
                    support( p, "de", 70 );
                    support( p, "A", 20 );
                    support( p, "E", 40 );
                }
                else {
                    support( p, "cd", 80 );
                    support( p, "D", 60 );
                }
                if ( i < 0 ) {
                    for( final PhylogenyNode t : p.getExternalNodes() ) {
                        all.add( t.getName() );
                    }
                    before = bySplit( p, all );
                    for( final String v : before.values() ) {
                        with += v.equals( "-" ) ? 0 : 1;
                    }
                    if ( ( before == null ) || ( with < 1 ) || ( with >= before.size() ) ) {
                        return fail( "precondition: some branches with support and some without" );
                    }
                    continue;
                }
                final String target = nodes.get( i ).getName();
                reRoot( p, nodes.get( i ) );
                p.externalNodesHaveChanged();
                p.recalculateNumberOfExternalDescendants( true );
                final Map<String, String> after = bySplit( p, all );
                if ( after == null ) {
                    return fail( "fixture " + which + ", re-rooted at " + target + ": the root's two halves disagree" );
                }
                if ( !before.equals( after ) ) {
                    return fail( "fixture " + which + ", re-rooted at " + target + ": every branch should keep its support.\n  before "
                            + before + "\n  after  " + after );
                }
            }
        }
        return true;
    }

    private static boolean fail( final String message ) {
        System.out.println( "  [RerootedBranchDataTest] " + message );
        return false;
    }
}
