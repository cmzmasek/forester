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
import java.util.Iterator;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * What {@link Phylogeny#reRoot(PhylogenyNode, double)} does with the properties that describe a BRANCH
 * ({@code applies_to="parent_branch"}, any ref -- a branch event such as a mutation): they follow their branch.
 * A node holds the properties of the branch ABOVE it, so on the path between the new root and the old one, where
 * every branch is now entered from its other end, they move to the node at that other end. The rules are joint
 * with Archaeopteryx.js (2026-12-21), since a tree saved after a re-rooting must be the same file from both:
 * <ul>
 * <li>a branch that kept its direction keeps its properties, untouched;</li>
 * <li>a branch whose direction turned: its properties move from its old lower node to its new one, and a branch
 *     event is {@link #turned(String) turned} (one written with a prefix, or as "123: A -> G");</li>
 * <li>the branch that receives the new root keeps its properties on the node that had them (they are not copied to
 *     the other half: an event happened once);</li>
 * <li>the two branches at a removed two-child old root become one: the child now below receives the turned
 *     properties of the child now above, followed by its own (the path runs through the first, then the second);</li>
 * <li>the old root's own (a root has no branch) move to the new root, unchanged.</li>
 * </ul>
 * A node that receives keeps its other properties in their order; what it receives follows them.
 * <p>
 * Used as: {@link #before} the re-rooting, {@link #after} it. Only the path to the old root is looked at.
 */
final class RerootedBranchProperties {

    /** The ref of a branch event, the only property whose text is turned. */
    static final String          BRANCH_EVENT_REF = "aptx:branch_event";
    /**
     * {@code <prefix>:[<prefix>:...]<from><position><to>}: "S:W34J", "nuc:A123G", "ORF1ab:nsp3:A123G", "S:Y409-".
     * At least ONE prefix (a gene, "nuc"): letters, digits, "_", "." and "-" only ("PB1-F2", "gp41.1"), and not
     * BEGINNING with a mutation followed by a joining character -- with several prefixes allowed, a list such as
     * "S:W34J-N:A1G" would otherwise read as ONE event with the prefix "W34J-N". A prefix that is a mutation's shape
     * and no more is a name ("A33R:K5R", a change in the gene A33R): a bare "A123G" is not told apart from a NAME of
     * that shape (the gene A33R) by anything in a file, and is left as written.
     */
    private static final Pattern SUBSTITUTION     = Pattern.compile( "((?:(?![A-Za-z*-][0-9]+[A-Za-z*-][^A-Za-z0-9:])[A-Za-z0-9_.-]+:)+)([A-Za-z*-])([0-9]+)([A-Za-z*-])" );
    /** {@code <position>: <from> -> <to>}, as {@code org.forester.tools.MutationInference} writes it. */
    private static final Pattern ARROW            = Pattern.compile( "([0-9]+): (\\S+) -> (\\S+)" );
    private final PhylogenyNode       _old_root;
    /** From the target's parent up to and including the old root. */
    private final List<PhylogenyNode> _path;
    /** The old root's child that is not on the path, where the old root has two children and will be removed. */
    private final PhylogenyNode       _other_child;

    private RerootedBranchProperties( final PhylogenyNode old_root,
                                      final List<PhylogenyNode> path,
                                      final PhylogenyNode other_child ) {
        _old_root = old_root;
        _path = path;
        _other_child = other_child;
    }

    /** To be called BEFORE the tree is re-rooted on the branch above {@code target} (not the root, not null). */
    static RerootedBranchProperties before( final Phylogeny phy, final PhylogenyNode target ) {
        final PhylogenyNode old_root = phy.getRoot();
        final List<PhylogenyNode> path = new ArrayList<PhylogenyNode>();
        PhylogenyNode n = target.getParent();
        while ( n != null ) {
            path.add( n );
            n = n.getParent();
        }
        PhylogenyNode other = null;
        if ( ( path.size() > 1 ) && ( old_root.getNumberOfDescendants() == 2 ) ) {
            final PhylogenyNode on_path = path.get( path.size() - 2 );
            other = old_root.getChildNode1() == on_path ? old_root.getChildNode2() : old_root.getChildNode1();
        }
        return new RerootedBranchProperties( old_root, path, other );
    }

    /** To be called AFTER the re-rooting: moves what the re-rooting left on the wrong branch. */
    void after( final Phylogeny phy ) {
        final PhylogenyNode new_root = phy.getRoot();
        if ( new_root == _old_root ) {
            return; // the root stayed (a target under a two-child root): no branch changed its direction
        }
        // take everything off first: a node on the path both gives its own and receives its neighbour's
        final List<List<Property>> taken = new ArrayList<List<Property>>();
        for( final PhylogenyNode n : _path ) {
            taken.add( take( n ) );
        }
        final int last = _path.size() - 1;
        for( int i = 0; i < last; ++i ) {
            final List<Property> events = taken.get( i );
            if ( events.isEmpty() ) {
                continue;
            }
            if ( ( i == ( last - 1 ) ) && ( _other_child != null ) ) {
                // the old root is gone: this branch and the other child's are one now, entered from this end
                final List<Property> own = take( _other_child );
                give( _other_child, turned( events ) );
                give( _other_child, own );
            }
            else {
                give( _path.get( i + 1 ), turned( events ) );
            }
        }
        give( new_root, taken.get( last ) );
    }

    /** Removes and returns the node's branch properties, in their order; its other properties keep theirs. */
    private static List<Property> take( final PhylogenyNode n ) {
        final List<Property> taken = new ArrayList<Property>();
        final PropertiesList pl = n.getNodeData().getProperties();
        if ( pl != null ) {
            for( final Iterator<Property> it = pl.getProperties().iterator(); it.hasNext(); ) {
                final Property p = it.next();
                if ( ( p != null ) && ( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ) ) {
                    taken.add( p );
                    it.remove();
                }
            }
        }
        return taken;
    }

    private static void give( final PhylogenyNode n, final List<Property> properties ) {
        if ( properties.isEmpty() ) {
            return;
        }
        if ( n.getNodeData().getProperties() == null ) {
            n.getNodeData().setProperties( new PropertiesList() );
        }
        for( final Property p : properties ) {
            n.getNodeData().getProperties().addProperty( p );
        }
    }

    private static List<Property> turned( final List<Property> properties ) {
        final List<Property> turned = new ArrayList<Property>();
        for( final Property p : properties ) {
            final String value = BRANCH_EVENT_REF.equals( p.getRef() ) ? turned( p.getValue() ) : null;
            // a NEW property: a copy of the tree (an undo snapshot) shares its property objects with the original
            turned.add( value == null ? p
                    : new Property( p.getRef(), value, p.getUnit(), p.getDataType(), p.getAppliesTo(), p.getIdRef() ) );
        }
        return turned;
    }

    /**
     * A branch event read from the branch's other end: "S:W34J" becomes "S:J34W", "nuc:A123G" "nuc:G123A",
     * "S:Y409-" "S:-409Y", "123: A -> G" "123: G -> A". Judged on the value without the white space around it, and
     * returned without it. The events of one branch keep their order: a branch states its net changes, the order
     * within it carries no meaning.
     *
     * @return null for a text that is neither form (an empty one, a bare "A123G" without a prefix, "S:del69-70",
     *         several events in one value): such an event moves with its branch as it is
     */
    static String turned( final String event ) {
        if ( event == null ) {
            return null;
        }
        final String e = event.trim();
        Matcher m = SUBSTITUTION.matcher( e );
        if ( m.matches() ) {
            return m.group( 1 ) + m.group( 4 ) + m.group( 3 ) + m.group( 2 );
        }
        m = ARROW.matcher( e );
        if ( m.matches() ) {
            return m.group( 1 ) + ": " + m.group( 3 ) + " -> " + m.group( 2 );
        }
        return null;
    }
}
