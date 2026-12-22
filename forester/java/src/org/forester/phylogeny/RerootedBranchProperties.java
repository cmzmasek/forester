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
 * <li>a branch whose direction turned: its properties move from its old lower node to its new one;</li>
 * <li>the branch that receives the new root keeps its properties on the node that had them (they are not copied to
 *     the other half: an event happened once);</li>
 * <li>the two branches at a removed two-child old root become one, on the child now below: it keeps its
 *     properties that are not branch events in their order, then receives the upper child's properties under
 *     another ref for which it has no branch property itself (a per-branch value must not be stated twice), then
 *     the upper child's branch events ({@code aptx:branch_event}), then its own branch events;</li>
 * <li>the old root's own (a root has no branch) move to the new root, unchanged.</li>
 * </ul>
 * A node that receives keeps its other properties in their order; what it receives follows them.
 * <p>
 * NOTHING IS TURNED: an event such as a mutation is stated from the root outward, and on a branch whose direction
 * turned it is moved as written. With events on its branches a re-rooted tree is therefore not meaningful; the
 * viewer refuses to re-root such a tree before it gets here (Christian, 2026-12-22). This library call stays
 * general and never refuses.
 * <p>
 * Used as: {@link #before} the re-rooting, {@link #after} it. Only the path to the old root is looked at.
 */
final class RerootedBranchProperties {

    /** The ref of an event stated on a branch (a mutation, a gain of a gene). */
    static final String               BRANCH_EVENT_REF = "aptx:branch_event";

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
            taken.add( take( n, false ) );
        }
        final int last = _path.size() - 1;
        for( int i = 0; i < last; ++i ) {
            final List<Property> events = taken.get( i );
            if ( events.isEmpty() ) {
                continue;
            }
            if ( ( i == ( last - 1 ) ) && ( _other_child != null ) ) {
                // the old root is gone: this branch and the other child's are one now, entered from this end
                // (only EVENTS are merged: a per-branch value under another ref would be stated twice, so the child
                // below keeps its own and takes the upper one's only for a ref it has none of)
                final List<Property> own_events = take( _other_child, true );
                final List<Property> upper_events = new ArrayList<Property>();
                final List<Property> upper_others = new ArrayList<Property>();
                for( final Property p : events ) {
                    if ( BRANCH_EVENT_REF.equals( p.getRef() ) ) {
                        upper_events.add( p );
                    }
                    else if ( !hasBranchProperty( _other_child, p.getRef() ) ) {
                        upper_others.add( p );
                    }
                }
                give( _other_child, upper_others );
                give( _other_child, upper_events );
                give( _other_child, own_events );
            }
            else {
                give( _path.get( i + 1 ), events );
            }
        }
        give( new_root, taken.get( last ) );
    }

    private static boolean hasBranchProperty( final PhylogenyNode n, final String ref ) {
        final PropertiesList pl = n.getNodeData().getProperties();
        if ( pl != null ) {
            for( final Property p : pl.getProperties() ) {
                if ( ( p != null ) && ( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ) && ref.equals( p.getRef() ) ) {
                    return true;
                }
            }
        }
        return false;
    }

    /** Removes and returns the node's branch properties (only its branch EVENTS where {@code events_only}), in
     *  their order; its other properties keep theirs. */
    private static List<Property> take( final PhylogenyNode n, final boolean events_only ) {
        final List<Property> taken = new ArrayList<Property>();
        final PropertiesList pl = n.getNodeData().getProperties();
        if ( pl != null ) {
            for( final Iterator<Property> it = pl.getProperties().iterator(); it.hasNext(); ) {
                final Property p = it.next();
                if ( ( p != null ) && ( p.getAppliesTo() == AppliesTo.PARENT_BRANCH )
                        && ( !events_only || BRANCH_EVENT_REF.equals( p.getRef() ) ) ) {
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
}
