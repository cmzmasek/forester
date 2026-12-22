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

import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;

/**
 * What becomes of the events stated on a branch ({@code aptx:branch_event} properties that apply to the parent
 * branch: a mutation, a gain of a gene) when a node is REMOVED and its branch becomes part of a child's: the child
 * receives them, AHEAD of its own, since they are nearer the root. Until this the child's branch gained the removed
 * node's length and lost its events, so a path with two mutations was saved with one. Joint with Archaeopteryx.js
 * (Christian, 2026-12-22):
 * <ul>
 * <li>the removed node's branch events go to the child as COPIES, as written (the direction is unchanged);</li>
 * <li>the child then holds its properties that are no branch events in their order, the received events in the
 *     removed node's order, then its own events in theirs; a child that receives nothing is not touched;</li>
 * <li>a root replaced by its one child: the same (a root's events state it against a reference, and so then does
 *     the new root's);</li>
 * <li>a node removed with SEVERAL children handed to its parent: each child receives its own copies;</li>
 * <li>nothing is cancelled or merged ("A1G" then "G1A" stay two): a branch lists what its pieces stated.</li>
 * </ul>
 * ONLY branch events: two branches become one here, and a per-branch value under another ref would be stated
 * twice. Such a property is left as support, colour and width are: the child keeps its own, the removed node's goes
 * with the node.
 */
final class MergedBranchEvents {

    static final String BRANCH_EVENT_REF = "aptx:branch_event";

    private MergedBranchEvents() {
    }

    private static boolean isEvent( final Property p ) {
        return ( p != null ) && ( p.getAppliesTo() == AppliesTo.PARENT_BRANCH ) && BRANCH_EVENT_REF.equals( p.getRef() );
    }

    /** Gives {@code child} copies of the branch events of {@code removed}, the node whose branch it takes over. */
    static void handDown( final PhylogenyNode removed, final PhylogenyNode child ) {
        if ( ( removed == null ) || ( child == null ) || ( removed.getNodeData().getProperties() == null ) ) {
            return;
        }
        final List<Property> received = new ArrayList<Property>();
        for( final Property p : removed.getNodeData().getProperties().getProperties() ) {
            if ( isEvent( p ) ) {
                received.add( new Property( p.getRef(), p.getValue(), p.getUnit(), p.getDataType(), p.getAppliesTo(),
                                            p.getIdRef() ) );
            }
        }
        if ( received.isEmpty() ) {
            return;
        }
        final List<Property> others = new ArrayList<Property>();
        final List<Property> own = new ArrayList<Property>();
        if ( child.getNodeData().getProperties() != null ) {
            for( final Property p : child.getNodeData().getProperties().getProperties() ) {
                ( isEvent( p ) ? own : others ).add( p );
            }
        }
        final PropertiesList merged = new PropertiesList();
        for( final Property p : others ) {
            merged.addProperty( p );
        }
        for( final Property p : received ) {
            merged.addProperty( p );
        }
        for( final Property p : own ) {
            merged.addProperty( p );
        }
        child.getNodeData().setProperties( merged );
    }
}
