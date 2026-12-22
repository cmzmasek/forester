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

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.NoSuchElementException;
import java.util.Vector;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.forester.io.parsers.nhx.NHXParser;
import org.forester.io.writers.PhylogenyWriter;
import org.forester.phylogeny.PhylogenyNode.NH_CONVERSION_SUPPORT_VALUE_STYLE;
import org.forester.phylogeny.data.BranchData;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.Identifier;
import org.forester.phylogeny.data.PhylogenyDataUtil;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Sequence;
import org.forester.phylogeny.data.SequenceRelation;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;
import org.forester.phylogeny.factories.PhylogenyFactory;
import org.forester.phylogeny.iterators.ExternalForwardIterator;
import org.forester.phylogeny.iterators.LevelOrderTreeIterator;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import org.forester.phylogeny.iterators.PostorderTreeIterator;
import org.forester.phylogeny.iterators.PreorderTreeIterator;
import org.forester.util.FailedConditionCheckException;
import org.forester.util.ForesterUtil;

public class Phylogeny {

    public final static boolean                                 ALLOW_MULTIPLE_PARENTS_DEFAULT = false;
    private PhylogenyNode                                       _root;
    private boolean                                             _rooted;
    private boolean                                             _allow_multiple_parents;
    private String                                              _name;
    private String                                              _type;
    private String                                              _description;
    private String                                              _distance_unit;
    private Confidence                                          _confidence;
    private Identifier                                          _identifier;
    private boolean                                             _rerootable;
    private boolean                                             _rootedness_declared;
    private HashMap<Long, PhylogenyNode>                        _id_to_node_map;
    private List<PhylogenyNode>                                 _external_nodes_set;
    private Collection<Sequence>                                _sequenceRelationQueries;
    private Collection<SequenceRelation.SEQUENCE_RELATION_TYPE> _relevant_sequence_relation_types;
    /** Tree-level properties: phyloXML {@code <property applies_to="phylogeny">} children of {@code <phylogeny>}
     *  (viewer/app metadata that describes the whole tree, NOT node data). Null when the tree carries none. */
    private PropertiesList                                      _properties;

    /**
     * Default Phylogeny constructor. Constructs an empty Phylogeny.
     */
    public Phylogeny() {
        init();
    }

    /**
     * Adds this Phylogeny to the list of child nodes of PhylogenyNode parent
     * and sets the parent of this to parent.
     *
     * @param n
     *            the PhylogenyNode to add
     */
    public void addAsChild( final PhylogenyNode parent ) {
        if ( isEmpty() ) {
            throw new IllegalArgumentException( "Attempt to add an empty tree." );
        }
        if ( !isRooted() ) {
            throw new IllegalArgumentException( "Attempt to add an unrooted tree." );
        }
        parent.addAsChild( getRoot() );
        externalNodesHaveChanged();
    }

    public void addAsSibling( final PhylogenyNode sibling ) {
        if ( isEmpty() ) {
            throw new IllegalArgumentException( "Attempt to add an empty tree." );
        }
        if ( !isRooted() ) {
            throw new IllegalArgumentException( "Attempt to add an unrooted tree." );
        }
        final int sibling_index = sibling.getChildNodeIndex();
        final PhylogenyNode new_node = new PhylogenyNode();
        final PhylogenyNode sibling_parent = sibling.getParent();
        new_node.setChild1( sibling );
        new_node.setChild2( getRoot() );
        new_node.setParent( sibling_parent );
        sibling.setParent( new_node );
        sibling_parent.setChildNode( sibling_index, new_node );
        final double new_dist = sibling.getDistanceToParent() == PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT
                ? PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT : sibling.getDistanceToParent() / 2;
        new_node.setDistanceToParent( new_dist );
        sibling.setDistanceToParent( new_dist );
        externalNodesHaveChanged();
    }

    /**
     * This calculates the height of the subtree emanating at n for rooted,
     * tree-shaped phylogenies
     *
     * Note. 06/29/2018 changed from recursive to iterative (stock overflow on very large trees) 
     *
     * @param n
     *            the root-node of a subtree
     * @return the height of the subtree emanating at n
     */
    public double calculateSubtreeHeight( final PhylogenyNode n, final boolean take_collapse_into_account ) {
        if ( n.isExternal() || ( take_collapse_into_account && n.isCollapse() ) ) {
            return n.getDistanceToParent() > 0 ? n.getDistanceToParent() : 0;
        }
        else {
            double max = 0;
            final List<PhylogenyNode> descs = n.getAllExternalDescendants();
            for( PhylogenyNode desc : descs ) {
                double h = 0;
                while( desc != n ) {
                    if ( take_collapse_into_account && desc.isCollapse() ) {
                        h = 0;
                    }
                    h += ( desc.getDistanceToParent() > 0 ? desc.getDistanceToParent() : 0 );
                    desc = desc.getParent();
                }
                h += ( desc.getDistanceToParent() > 0 ? desc.getDistanceToParent() : 0 );
                if ( h > max ) {
                    max = h;
                }
            }
            return max;
        }
    }

    public void clearHashIdToNodeMap() {
        setIdToNodeMap( null );
    }

    /**
     * Returns a deep copy of this Phylogeny.
     * <p>
     * (The resulting Phylogeny has its references in the external nodes
     * corrected, if they are lacking/obsolete in this.)
     */
    public Phylogeny copy() {
        return copy( _root );
    }

    /**
     * Returns a deep copy of this Phylogeny.
     * <p>
     * (The resulting Phylogeny has its references in the external nodes
     * corrected, if they are lacking/obsolete in this.)
     */
    public Phylogeny copy( final PhylogenyNode source ) {
        final Phylogeny tree = new Phylogeny();
        if ( isEmpty() ) {
            tree.init();
            return tree;
        }
        tree._rooted = _rooted;
        tree._rootedness_declared = _rootedness_declared;
        tree._name = new String( _name );
        tree._description = new String( _description );
        tree._type = new String( _type );
        tree._rerootable = _rerootable;
        tree._distance_unit = new String( _distance_unit );
        if ( _confidence != null ) {
            tree._confidence = ( Confidence ) _confidence.copy();
        }
        if ( _identifier != null ) {
            tree._identifier = ( Identifier ) _identifier.copy();
        }
        // tree-level properties must survive the copy -- this is the undo-snapshot path (phy.copy()). The list is
        // INDEPENDENT (add/remove on the copy does not touch the original); the Property objects are shared, which is
        // safe ONLY because tree-level properties are always REPLACED (strip + add a fresh Property; see
        // TreeAppProperty), never mutated in place -- so a snapshot's values can't change under it. A future consumer
        // that edits a phylogeny Property in place would corrupt every undo snapshot: strip-and-add, never setValue().
        // (Same shallow-per-element idiom as NodeData.copy().)
        if ( _properties != null ) {
            tree._properties = ( PropertiesList ) _properties.copy();
        }
        tree.setAllowMultipleParents( isAllowMultipleParents() );
        tree._root = PhylogenyMethods.copySubTree( source );
        return tree;
    }

    /**
     * Returns a shallow copy of this Phylogeny.
     * <p>
     * (The resulting Phylogeny has its references in the external nodes
     * corrected, if they are lacking/obsolete in this.)
     */
    public Phylogeny copyShallow() {
        return copyShallow( _root );
    }

    public Phylogeny copyShallow( final PhylogenyNode source ) {
        final Phylogeny tree = new Phylogeny();
        if ( isEmpty() ) {
            tree.init();
            return tree;
        }
        tree._rooted = _rooted;
        tree._rootedness_declared = _rootedness_declared;
        tree._name = _name;
        tree._description = _description;
        tree._type = _type;
        tree._rerootable = _rerootable;
        tree._distance_unit = _distance_unit;
        tree._confidence = _confidence;
        tree._identifier = _identifier;
        tree._properties = _properties; // shallow: shared by reference, like _confidence/_identifier above
        tree.setAllowMultipleParents( isAllowMultipleParents() );
        tree._root = PhylogenyMethods.copySubTreeShallow( source );
        return tree;
    }

    /**
     * Need to call clearHashIdToNodeMap() afterwards (not done automatically
     * to allow client multiple deletions in linear time).
     * Need to call 'recalculateNumberOfExternalDescendants(boolean)' after this
     * if tree is to be displayed.
     *
     * @param remove_us the parent node of the subtree to be deleted
     */
    public void deleteSubtree( final PhylogenyNode remove_us, final boolean collapse_resulting_node_with_one_desc ) {
        if ( isEmpty() || ( remove_us.isRoot() && ( getNumberOfExternalNodes() != 1 ) ) ) {
            return;
        }
        if ( remove_us.isRoot() && ( getNumberOfExternalNodes() == 1 ) ) {
            init();
        }
        else if ( !collapse_resulting_node_with_one_desc ) {
            remove_us.getParent().removeChildNode( remove_us );
        }
        else {
            final PhylogenyNode removed_node = remove_us;
            final PhylogenyNode p = remove_us.getParent();
            if ( p.isRoot() ) {
                if ( p.getNumberOfDescendants() == 2 ) {
                    // (the child takes over what the root's branch and its own state: see MergedBranchEvents)
                    if ( removed_node.isFirstChildNode() ) {
                        MergedBranchEvents.handDown( p, p.getChildNode( 1 ) );
                        setRoot( getRoot().getChildNode( 1 ) );
                        getRoot().setParent( null );
                    }
                    else {
                        MergedBranchEvents.handDown( p, p.getChildNode( 0 ) );
                        setRoot( getRoot().getChildNode( 0 ) );
                        getRoot().setParent( null );
                    }
                }
                else {
                    p.removeChildNode( removed_node.getChildNodeIndex() );
                }
            }
            else {
                final PhylogenyNode pp = removed_node.getParent().getParent();
                if ( p.getNumberOfDescendants() == 2 ) {
                    final int pi = p.getChildNodeIndex();
                    if ( removed_node.isFirstChildNode() ) {
                        p.getChildNode( 1 )
                                .setDistanceToParent( PhylogenyMethods.addPhylogenyDistances( p.getDistanceToParent(),
                                                                                              p.getChildNode( 1 )
                                                                                                      .getDistanceToParent() ) );
                        MergedBranchEvents.handDown( p, p.getChildNode( 1 ) );
                        pp.setChildNode( pi, p.getChildNode( 1 ) );
                    }
                    else {
                        p.getChildNode( 0 )
                                .setDistanceToParent( PhylogenyMethods.addPhylogenyDistances( p.getDistanceToParent(),
                                                                                              p.getChildNode( 0 )
                                                                                                      .getDistanceToParent() ) );
                        MergedBranchEvents.handDown( p, p.getChildNode( 0 ) );
                        pp.setChildNode( pi, p.getChildNode( 0 ) );
                    }
                }
                else {
                    p.removeChildNode( removed_node.getChildNodeIndex() );
                }
            }
        }
        remove_us.removeConnections();
        externalNodesHaveChanged();
    }

    public void externalNodesHaveChanged() {
        _external_nodes_set = null;
    }

    public String[] getAllExternalNodeNames() {
        int i = 0;
        if ( isEmpty() ) {
            return null;
        }
        final String[] names = new String[ getNumberOfExternalNodes() ];
        for( final PhylogenyNodeIterator iter = iteratorExternalForward(); iter.hasNext(); ) {
            names[ i++ ] = new String( iter.next().getName() );
        }
        return names;
    }

    public Confidence getConfidence() {
        return _confidence;
    }

    public String getDescription() {
        return _description;
    }

    /** The tree-level {@code <property applies_to="phylogeny">} list, or {@code null} if this tree carries none.
     *  Mirrors {@link org.forester.phylogeny.data.NodeData#getProperties()} (nullable). */
    public PropertiesList getProperties() {
        return _properties;
    }

    public boolean isHasProperties() {
        return ( _properties != null ) && ( _properties.size() > 0 );
    }

    public String getDistanceUnit() {
        return _distance_unit;
    }

    public final static Phylogeny createInstanceFromNhxString( final String nhx ) throws IOException {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        return factory.create( nhx, new NHXParser() )[ 0 ];
    }

    /**
     *
     * Warning. The order of the returned nodes is random
     * -- and hence cannot be relied on.
     *
     * @return Unordered set of PhylogenyNode
     */
    public List<PhylogenyNode> getExternalNodes() {
        if ( _external_nodes_set == null ) {
            _external_nodes_set = new ArrayList<PhylogenyNode>();
            for( final PhylogenyNodeIterator it = iteratorPostorder(); it.hasNext(); ) {
                final PhylogenyNode n = it.next();
                if ( n.isExternal() ) {
                    _external_nodes_set.add( n );
                }
            }
        }
        return _external_nodes_set;
    }

    /**
     * Returns the first external PhylogenyNode.
     */
    public PhylogenyNode getFirstExternalNode() {
        if ( isEmpty() ) {
            throw new FailedConditionCheckException( "attempt to obtain first external node of empty phylogeney" );
        }
        PhylogenyNode node = getRoot();
        while ( node.isInternal() ) {
            node = node.getFirstChildNode();
        }
        return node;
    }

    /**
     * This calculates the height for rooted, tree-shaped phylogenies. The
     * height is the longest distance from the root to an external node.
     *
     * @return the height for rooted, tree-shaped phylogenies
     */
    public double calculateHeight( final boolean take_collapse_into_account ) {
        if ( isEmpty() ) {
            return 0.0;
        }
        return calculateSubtreeHeight( getRoot(), take_collapse_into_account );
    }

    public Identifier getIdentifier() {
        return _identifier;
    }

    /**
     * Returns the name of this Phylogeny.
     */
    public String getName() {
        return _name;
    }

    /**
     * Finds the PhylogenyNode of this Phylogeny which has a matching ID number.
     * @return PhylogenyNode with matching ID, null if not found
     */
    public PhylogenyNode getNode( final long id ) throws NoSuchElementException {
        if ( isEmpty() ) {
            throw new NoSuchElementException( "attempt to get node in an empty phylogeny" );
        }
        if ( ( getIdToNodeMap() == null ) || getIdToNodeMap().isEmpty() ) {
            reHashIdToNodeMap();
        }
        return getIdToNodeMap().get( id );
    }

    /**
     * Returns a PhylogenyNode of this Phylogeny which has a matching name.
     * Throws an Exception if seqname is not present in this or not unique.
     *
     * @param name
     *            name (String) of PhylogenyNode to find
     * @return PhylogenyNode with matchin name
     */
    public PhylogenyNode getNode( final String name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = getNodes( name );
        if ( ( nodes == null ) || ( nodes.size() < 1 ) ) {
            throw new IllegalArgumentException( "node named \"" + name + "\" not found" );
        }
        if ( nodes.size() > 1 ) {
            throw new IllegalArgumentException( "node named \"" + name + "\" not unique" );
        }
        return nodes.get( 0 );
    }

    public PhylogenyNode getNodePartialMatch( final String name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = getNodesPartialMatch( name );
        if ( ( nodes == null ) || ( nodes.size() < 1 ) ) {
            throw new IllegalArgumentException( "node with \"" + name + "\" not found" );
        }
        if ( nodes.size() > 1 ) {
            throw new IllegalArgumentException( "node with \"" + name + "\" not unique" );
        }
        return nodes.get( 0 );
    }

    /**
     * This is time-inefficient since it runs a iterator each time it is called.
     *
     */
    public int getNodeCount() {
        if ( isEmpty() ) {
            return 0;
        }
        int c = 0;
        for( final PhylogenyNodeIterator it = iteratorPreorder(); it.hasNext(); it.next() ) {
            ++c;
        }
        return c;
    }

    /**
     * Returns a List with references to all Nodes of this Phylogeny which have
     * a matching name.
     *
     * @param name
     *            name (String) of Nodes to find
     * @return Vector of references to Nodes of this Phylogeny with matching
     *         names
     * @see #getNodesWithMatchingSpecies(String)
     */
    public List<PhylogenyNode> getNodes( final String name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getName().equals( name ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    public List<PhylogenyNode> getNodesPartialMatch( final String name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getName().indexOf(name) > -1 ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    public List<PhylogenyNode> getNodes( final Pattern p ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getName() != null ) {
                final Matcher m = p.matcher( n.getName() );
                if ( m.find() ) {
                    nodes.add( n );
                }
            }
        }
        return nodes;
    }

    public List<PhylogenyNode> getNodesViaSequenceName( final String seq_name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getNodeData().isHasSequence() && n.getNodeData().getSequence().getName().equals( seq_name ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    public List<PhylogenyNode> getNodesViaSequenceSymbol( final String seq_name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getNodeData().isHasSequence() && n.getNodeData().getSequence().getSymbol().equals( seq_name ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    public List<PhylogenyNode> getNodesViaGeneName( final String seq_name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getNodeData().isHasSequence() && n.getNodeData().getSequence().getGeneName().equals( seq_name ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    public List<PhylogenyNode> getNodesViaTaxonomyCode( final String taxonomy_code ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getNodeData().isHasTaxonomy()
                    && n.getNodeData().getTaxonomy().getTaxonomyCode().equals( taxonomy_code ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }
    
    public List<PhylogenyNode> getNodesViaScientificName( final String scientific_name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( n.getNodeData().isHasTaxonomy()
                    && n.getNodeData().getTaxonomy().getScientificName().equals( scientific_name ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    /**
     * Returns a Vector with references to all Nodes of this Phylogeny which
     * have a matching species name.
     *
     * @param specname
     *            species name (String) of Nodes to find
     * @return Vector of references to Nodes of this Phylogeny with matching
     *         species names.
     * @see #getNodes(String)
     */
    public List<PhylogenyNode> getNodesWithMatchingSpecies( final String specname ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode n = iter.next();
            if ( PhylogenyMethods.getSpecies( n ).equals( specname ) ) {
                nodes.add( n );
            }
        }
        return nodes;
    }

    public PhylogenyNode getNodeViaSequenceName( final String seq_name ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = getNodesViaSequenceName( seq_name );
        if ( ( nodes == null ) || ( nodes.size() < 1 ) ) {
            throw new IllegalArgumentException( "node with sequence named [" + seq_name + "] not found" );
        }
        if ( nodes.size() > 1 ) {
            throw new IllegalArgumentException( "node with sequence named [" + seq_name + "] not unique" );
        }
        return nodes.get( 0 );
    }

    public PhylogenyNode getNodeViaTaxonomyCode( final String taxonomy_code ) {
        if ( isEmpty() ) {
            return null;
        }
        final List<PhylogenyNode> nodes = getNodesViaTaxonomyCode( taxonomy_code );
        if ( ( nodes == null ) || ( nodes.size() < 1 ) ) {
            throw new IllegalArgumentException( "node with taxonomy code \"" + taxonomy_code + "\" not found" );
        }
        if ( nodes.size() > 1 ) {
            throw new IllegalArgumentException( "node with taxonomy code \"" + taxonomy_code + "\" not unique" );
        }
        return nodes.get( 0 );
    }

    public int getNumberOfBranches() {
        if ( isEmpty() ) {
            return 0;
        }
        int c = 0;
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); iter.next() ) {
            ++c;
        }
        if ( !isRooted() ) {
            --c;
        }
        return c;
    }

    public int getNumberOfInternalNodes() {
        if ( isEmpty() ) {
            return 0;
        }
        int c = 0;
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            if ( iter.next().isInternal() ) {
                ++c;
            }
        }
        if ( !isRooted() ) {
            --c;
        }
        return c;
    }

    /**
     * Returns the sum of external Nodes of this Phylogeny (int).
     */
    public int getNumberOfExternalNodes() {
        if ( isEmpty() ) {
            return 0;
        }
        return getExternalNodes().size();
    }

    /**
     * Returns all paralogs of the external PhylogenyNode n of this Phylogeny.
     * paralog are returned as List of node references.
     * <p>
     * PRECONDITION: This tree must be binary and rooted, and speciation -
     * duplication need to be assigned for each of its internal Nodes.
     * <p>
     * Returns null if this Phylogeny is empty or if n is internal.
     * <p>
     * (Last modified: 11/22/00) Olivier CHABROL :
     * olivier.chabrol@univ-provence.fr
     *
     * @param n
     *            external PhylogenyNode whose orthologs are to be returned
     * @return Vector of references to all orthologous Nodes of PhylogenyNode n
     *         of this Phylogeny, null if this Phylogeny is empty or if n is
     *         internal
     */
    public List<PhylogenyNode> getParalogousNodes( final PhylogenyNode n, final String[] taxonomyCodeRange ) {
        PhylogenyNode node = n;
        PhylogenyNode prev = null;
        final List<PhylogenyNode> v = new ArrayList<PhylogenyNode>();
        final Map<PhylogenyNode, List<String>> map = new HashMap<PhylogenyNode, List<String>>();
        getTaxonomyMap( getRoot(), map );
        if ( !node.isExternal() || isEmpty() ) {
            return null;
        }
        final String searchNodeSpeciesId = PhylogenyMethods.getTaxonomyIdentifier( n );
        if ( !node.isExternal() || isEmpty() ) {
            return null;
        }
        List<String> taxIdList = null;
        final List<String> taxonomyCodeRangeList = Arrays.asList( taxonomyCodeRange );
        while ( !node.isRoot() ) {
            prev = node;
            node = node.getParent();
            taxIdList = map.get( node );
            if ( node.isDuplication() && isContains( taxIdList, taxonomyCodeRangeList ) ) {
                if ( node.getChildNode1() == prev ) {
                    v.addAll( getNodeByTaxonomyID( searchNodeSpeciesId,
                                                   node.getChildNode2().getAllExternalDescendants() ) );
                }
                else {
                    v.addAll( getNodeByTaxonomyID( searchNodeSpeciesId,
                                                   node.getChildNode1().getAllExternalDescendants() ) );
                }
            }
        }
        return v;
    }

    public Collection<SequenceRelation.SEQUENCE_RELATION_TYPE> getRelevantSequenceRelationTypes() {
        if ( _relevant_sequence_relation_types == null ) {
            _relevant_sequence_relation_types = new Vector<SequenceRelation.SEQUENCE_RELATION_TYPE>();
        }
        return _relevant_sequence_relation_types;
    }

    /**
     * Returns the root PhylogenyNode of this Phylogeny.
     */
    public PhylogenyNode getRoot() {
        return _root;
    }

    public Collection<Sequence> getSequenceRelationQueries() {
        return _sequenceRelationQueries;
    }

    public String getType() {
        return _type;
    }

    /**
     * Deletes this Phylogeny.
     */
    public void init() {
        _root = null;
        _rooted = false;
        _rootedness_declared = false;
        _name = "";
        _description = "";
        _type = "";
        _distance_unit = "";
        _id_to_node_map = null;
        _confidence = null;
        _identifier = null;
        _properties = null;
        _rerootable = true;
        setAllowMultipleParents( Phylogeny.ALLOW_MULTIPLE_PARENTS_DEFAULT );
    }

    /**
     * Returns whether this is a completely binary tree (i.e. all internal nodes
     * are bifurcations).
     *
     */
    public boolean isCompletelyBinary() {
        if ( isEmpty() ) {
            return false;
        }
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode node = iter.next();
            if ( node.isInternal() && ( node.getNumberOfDescendants() != 2 ) ) {
                return false;
            }
        }
        return true;
    }

    public boolean isCompletelyBinaryAllow3ChildrenAtRoot() {
        if ( isEmpty() ) {
            return false;
        }
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode node = iter.next();
            if ( node.isRoot() ) {
                if ( node.isInternal()
                        && ( ( node.getNumberOfDescendants() != 2 ) && ( node.getNumberOfDescendants() != 3 ) ) ) {
                    return false;
                }
            }
            else {
                if ( node.isInternal() && ( node.getNumberOfDescendants() != 2 ) ) {
                    return false;
                }
            }
        }
        return true;
    }

    /**
     * Checks whether a Phylogeny object is deleted (or empty).
     *
     * @return true if the tree is deleted (or empty), false otherwise
     */
    public boolean isEmpty() {
        return ( getRoot() == null );
    }

    public boolean isRerootable() {
        return _rerootable;
    }

    /**
     * Returns true is this Phylogeny is rooted.
     */
    public boolean isRooted() {
        return _rooted;
    } // isRooted()

    public boolean isTree() {
        return true;
    }

    public PhylogenyNodeIterator iteratorExternalForward() {
        return new ExternalForwardIterator( this );
    }

    public PhylogenyNodeIterator iteratorLevelOrder() {
        return new LevelOrderTreeIterator( this );
    }

    public PhylogenyNodeIterator iteratorPostorder() {
        return new PostorderTreeIterator( this );
    }

    public PhylogenyNodeIterator iteratorPreorder() {
        return new PreorderTreeIterator( this );
    }

    /**
     * Resets the ID numbers of the nodes of this Phylogeny in level order,
     * starting with start_label (for the root). <br>
     * WARNING. After this method has been called, node IDs are no longer
     * unique.
     */
    public void levelOrderReID() {
        if ( isEmpty() ) {
            return;
        }
        _id_to_node_map = null;
        long max = 0;
        for( final PhylogenyNodeIterator it = iteratorPreorder(); it.hasNext(); ) {
            final PhylogenyNode node = it.next();
            if ( node.isRoot() ) {
                node.setId( PhylogenyNode.getNodeCount() );
            }
            else {
                node.setId( node.getParent().getId() + 1 );
                if ( node.getId() > max ) {
                    max = node.getId();
                }
            }
        }
        PhylogenyNode.setNodeCount( max + 1 );
    }

    /**
     * Prints descriptions of all external Nodes of this Phylogeny to
     * System.out.
     */
    public void printExtNodes() {
        if ( isEmpty() ) {
            return;
        }
        for( final PhylogenyNodeIterator iter = iteratorExternalForward(); iter.hasNext(); ) {
            System.out.println( iter.next() + "\n" );
        }
    }

    /**
     * (Re)counts the number of children for each PhylogenyNode of this
     * Phylogeny. As an example, this method needs to be called after a
     * Phylogeny has been reRooted and it is to be displayed.
     *
     * @param consider_collapsed_nodes
     *            set to true to take into account collapsed nodes (collapsed
     *            nodes have 1 child).
     */
    public void recalculateNumberOfExternalDescendants( final boolean consider_collapsed_nodes ) {
        if ( isEmpty() ) {
            return;
        }
        for( final PhylogenyNodeIterator iter = iteratorPostorder(); iter.hasNext(); ) {
            final PhylogenyNode node = iter.next();
            if ( node.isExternal() || ( consider_collapsed_nodes && node.isCollapse() ) ) {
                node.setSumExtNodes( 1 );
            }
            else {
                int sum = 0;
                for( int i = 0; i < node.getNumberOfDescendants(); ++i ) {
                    sum += node.getChildNode( i ).getNumberOfExternalNodes();
                }
                node.setSumExtNodes( sum );
            }
        }
    }

    /**
     * Places the root of this Phylogeny on the parent branch of the
     * PhylogenyNode with a corresponding ID. The new root is always placed on
     * the middle of the branch. If the resulting reRooted Phylogeny is to be
     * used any further, in most cases the following methods have to be called
     * on the resulting Phylogeny:
     * <p>
     * <li>recalculateNumberOfExternalDescendants(boolean)
     * <li>recalculateAndReset()
     *
     * @param id
     *            ID (int) of PhylogenyNode of this Phylogeny
     */
    public void reRoot( final long id ) {
        reRoot( getNode( id ) );
    }

    /**
     * Places the root of this Phylogeny on the parent branch PhylogenyNode n.
     * The new root is always placed on the middle of the branch.
     * <p>
     * If the resulting reRooted Phylogeny is to be used any further, in most
     * cases the following three methods have to be called on the resulting
     * Phylogeny:
     * <ul>
     * <li>recalculateNumberOfExternalDescendants(boolean) <li>recalculateAndReset()
     * </ul>
     * <p>
     * (Last modified: 10/01/01)
     *
     * @param n
     *            PhylogenyNode of this Phylogeny\
     */
    public void reRoot( final PhylogenyNode n ) {
        reRoot( n, -1 );
    }

    /**
     * As {@link #reRoot(PhylogenyNode)}, with the new root at the given distance from {@code n} (a negative one:
     * the middle of the branch). Branch data (width, colour, confidences) and the properties that describe a
     * branch ({@code applies_to="parent_branch"}) follow their branch: {@link RerootedBranchProperties}.
     */
    public void reRoot( final PhylogenyNode n, final double distance_n_to_parent ) {
        if ( isEmpty() || ( getNumberOfExternalNodes() < 2 ) ) {
            return;
        }
        setRooted( true );
        if ( n.isRoot() ) {
            return;
        }
        final RerootedBranchProperties branch_properties = RerootedBranchProperties.before( this, n );
        moveRoot( n, distance_n_to_parent );
        branch_properties.after( this );
    }

    private static BranchData copyOfBranchData( final PhylogenyNode n ) {
        return hasBranchData( n ) ? ( BranchData ) n.getBranchDataDirectly().copy() : null;
    }

    /**
     * Whether a node's branch states a support value, a colour or a width. An EMPTY branch data object is none:
     * merely asking a node for its branch data creates one (the window does, before every re-rooting).
     */
    private static boolean hasBranchData( final PhylogenyNode n ) {
        final BranchData d = n.getBranchDataDirectly();
        return ( d != null ) && ( d.isHasConfidences() || d.isHasBranchColor() || d.isHasBranchWidth() );
    }

    private void moveRoot( final PhylogenyNode n, final double distance_n_to_parent ) {
        if ( n.getParent().isRoot() ) {
            if ( ( n.getParent().getNumberOfDescendants() == 2 ) && ( distance_n_to_parent >= 0 ) ) {
                final double d = n.getParent().getChildNode1().getDistanceToParent()
                        + n.getParent().getChildNode2().getDistanceToParent();
                PhylogenyNode other;
                if ( n.getChildNodeIndex() == 0 ) {
                    other = n.getParent().getChildNode2();
                }
                else {
                    other = n.getParent().getChildNode1();
                }
                n.setDistanceToParent( distance_n_to_parent );
                final double dm = d - distance_n_to_parent;
                if ( dm >= 0 ) {
                    other.setDistanceToParent( dm );
                }
                else {
                    other.setDistanceToParent( 0 );
                }
            }
            if ( n.getParent().getNumberOfDescendants() > 2 ) {
                final int index = n.getChildNodeIndex();
                final double dn = n.getDistanceToParent();
                final PhylogenyNode prev_root = getRoot();
                prev_root.getDescendants().remove( index );
                final PhylogenyNode new_root = new PhylogenyNode();
                new_root.setChildNode( 0, n );
                new_root.setChildNode( 1, prev_root );
                // the old root's new branch is the other half of n's: n's data or none (never its own stale data)
                prev_root.setBranchData( copyOfBranchData( n ) );
                setRoot( new_root );
                if ( distance_n_to_parent >= 0 ) {
                    n.setDistanceToParent( distance_n_to_parent );
                    final double d = dn - distance_n_to_parent;
                    if ( d >= 0 ) {
                        prev_root.setDistanceToParent( d );
                    }
                    else {
                        prev_root.setDistanceToParent( 0 );
                    }
                }
                else {
                    if ( dn >= 0 ) {
                        final double d = dn / 2.0;
                        n.setDistanceToParent( d );
                        prev_root.setDistanceToParent( d );
                    }
                }
            }
        }
        else {
            PhylogenyNode a = n;
            PhylogenyNode b = null;
            PhylogenyNode c = null;
            final PhylogenyNode new_root = new PhylogenyNode();
            double distance1 = 0.0;
            double distance2 = 0.0;
            BranchData branch_data_1 = null;
            BranchData branch_data_2 = null;
            b = a.getParent();
            c = b.getParent();
            new_root.setChildNode( 0, a );
            new_root.setChildNode( 1, b );
            distance1 = c.getDistanceToParent();
            if ( c.getBranchDataDirectly() != null ) {
                branch_data_1 = ( BranchData ) c.getBranchDataDirectly().copy();
            }
            c.setDistanceToParent( b.getDistanceToParent() );
            // each takes the data of the branch it is now under, or NONE where that branch had none: a node left
            // with its own would show the support, colour and width of its OLD branch on another one
            c.setBranchData( copyOfBranchData( b ) );
            b.setBranchData( copyOfBranchData( a ) );
            // New root is always placed in the middle of the branch:
            if ( a.getDistanceToParent() == PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT ) {
                b.setDistanceToParent( PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT );
            }
            else {
                if ( distance_n_to_parent >= 0.0 ) {
                    final double diff = a.getDistanceToParent() - distance_n_to_parent;
                    a.setDistanceToParent( distance_n_to_parent );
                    b.setDistanceToParent( diff >= 0.0 ? diff : 0.0 );
                }
                else {
                    final double d = a.getDistanceToParent() / 2.0;
                    a.setDistanceToParent( d );
                    b.setDistanceToParent( d );
                }
            }
            b.setChildNodeOnly( a.getChildNodeIndex( b ), c );
            // moving to the old root, swapping references:
            while ( !c.isRoot() ) {
                a = b;
                b = c;
                c = c.getParent();
                b.setChildNodeOnly( a.getChildNodeIndex( b ), c );
                b.setParent( a );
                distance2 = c.getDistanceToParent();
                branch_data_2 = c.getBranchDataDirectly();
                c.setDistanceToParent( distance1 );
                c.setBranchData( branch_data_1 );
                distance1 = distance2;
                branch_data_1 = branch_data_2;
            }
            // removing the old root:
            if ( c.getNumberOfDescendants() == 2 ) {
                final PhylogenyNode node = c.getChildNode( 1 - b.getChildNodeIndex( c ) );
                node.setParent( b );
                if ( ( c.getDistanceToParent() == PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT )
                        && ( node.getDistanceToParent() == PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT ) ) {
                    node.setDistanceToParent( PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT );
                }
                else {
                    node.setDistanceToParent( ( c.getDistanceToParent() >= 0.0 ? c.getDistanceToParent() : 0.0 )
                            + ( node.getDistanceToParent() >= 0.0 ? node.getDistanceToParent() : 0.0 ) );
                }
                // the two branches at the old root become one: the path side's data where it has some, else the
                // other child keeps its own
                if ( hasBranchData( c ) ) {
                    node.setBranchData( copyOfBranchData( c ) );
                }
                for( int i = 0; i < b.getNumberOfDescendants(); ++i ) {
                    if ( b.getChildNode( i ) == c ) {
                        b.setChildNodeOnly( i, node );
                        break;
                    }
                }
            }
            else {
                c.setParent( b );
                c.removeChildNode( b.getChildNodeIndex( c ) );
            }
            setRoot( new_root );
        }
    }

    /**
     * Sets all Nodes of this Phylogeny to not-collapsed.
     * <p>
     * In most cases methods adjustNodeCount(false) and recalculateAndReset()
     * need to be called after this method has been called.
     */
    public void setAllNodesToNotCollapse() {
        if ( isEmpty() ) {
            return;
        }
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode node = iter.next();
            node.setCollapse( false );
        }
    }

    public void setConfidence( final Confidence confidence ) {
        _confidence = confidence;
    }

    public void setDescription( final String description ) {
        _description = description;
    }

    public void setDistanceUnit( final String _distance_unit ) {
        this._distance_unit = _distance_unit;
    }

    public void setProperties( final PropertiesList properties ) {
        _properties = properties;
    }

    public void setIdentifier( final Identifier identifier ) {
        _identifier = identifier;
    }

    public void setIdToNodeMap( final HashMap<Long, PhylogenyNode> idhash ) {
        _id_to_node_map = idhash;
    }

    /**
     * Sets the indicators of all Nodes of this Phylogeny to 0.
     */
    public void setIndicatorsToZero() {
        if ( isEmpty() ) {
            return;
        }
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            iter.next().setIndicator( ( byte ) 0 );
        }
    } // setIndicatorsToZero()

    /**
     * Sets the name of this Phylogeny to s.
     */
    public void setName( final String s ) {
        _name = s;
    }

    public void setRelevantSequenceRelationTypes( final Collection<SequenceRelation.SEQUENCE_RELATION_TYPE> types ) {
        _relevant_sequence_relation_types = types;
    }

    public void setRerootable( final boolean rerootable ) {
        _rerootable = rerootable;
    }

    /**
     * Sets the root of this Phylogeny, and drops the external-node cache with it.
     * <p>
     * The cache ({@link #getExternalNodes()}, and so {@link #getNumberOfExternalNodes()}) describes the tree
     * that HUNG OFF THE OLD ROOT. Replacing the root replaces the topology wholesale, so a cache that
     * survives it answers about a tree this Phylogeny no longer is -- measured, a two-tip tree whose count
     * had been asked for once and was then given a five-tip root went on reporting two. Every other
     * structural mutator here already invalidates; this was the one that did not.
     * <p>
     * The one caller that reaches this on a warm cache, {@code PhylogenyMethods.removeNode}'s root branch,
     * happens to be unharmed -- it drops a root with a single descendant, which changes no node's
     * externality -- so this fixes a defect that was latent there and live for anyone else.
     */
    public void setRoot( final PhylogenyNode n ) {
        _root = n;
        externalNodesHaveChanged();
    }

    /**
     * Sets whether this Phylogeny is rooted or not.
     */
    public void setRooted( final boolean b ) {
        _rooted = b;
    }

    /**
     * Records whether the source file DECLARED this tree's rootedness (phyloXML {@code rooted="..."}, Nexus
     * {@code [&R]}/{@code [&U]}). A plain Newick tree declares nothing, so its {@link #isRooted()} false means
     * "unknown", not "unrooted".
     */
    public void setRootednessDeclared( final boolean declared ) {
        _rootedness_declared = declared;
    }

    public boolean isRootednessDeclared() {
        return _rootedness_declared;
    }

    /** True only when the file declared this tree unrooted (and it has not been rooted since). */
    public boolean isDeclaredUnrooted() {
        return _rootedness_declared && !_rooted;
    }

    public void setSequenceRelationQueries( final Collection<Sequence> sequencesByName ) {
        _sequenceRelationQueries = sequencesByName;
    }

    public void setType( final String type ) {
        _type = type;
    }

    /**
     * The largest tree {@link #toAscii()} will draw, in external nodes -- and, because a tree deeper than it
     * is wide is just as unprintable, the deepest as well.
     * <p>
     * Chosen against the trees this project actually handles rather than picked: the largest shipped demo is
     * ~530 tips and the largest real trees built with it are ~830, so it refuses only output nobody could
     * look at. Note it counts TIPS, not lines: a named internal node earns a line of its own, so a tree with
     * a name on every internal node draws up to about twice this many.
     */
    public final static int MAX_ASCII_EXTERNAL_NODES = 1000;

    /**
     * This tree drawn as plain ASCII, one line per tip, for looking at on a terminal while developing.
     * <p>
     * Structure and names, nothing else: no branch lengths, no support values, no dates, no domains. A node's
     * name is the one {@link #toNewHampshire()} would write for it -- {@code newHampshireLabel}, which falls
     * back from the node's own name through its taxonomy and its sequence -- so the two can never disagree
     * about what a node is called, and a tree whose tips carry their identity in {@code <taxonomy>} rather
     * than in {@code <name>} (much of real phyloXML) does not draw as a column of blank lines.
     * <p>
     * A node earns a line only by being a tip or by carrying a label. An unnamed internal node -- in a gene
     * tree, most of them -- contributes its elbow and nothing else, so its first child continues on the same
     * line: the elbows already say a branch point is there, and a line repeating it is a line wasted.
     * <p>
     * ASCII only, deliberately -- box-drawing characters turn to mojibake on a terminal with the wrong
     * encoding, which is exactly where this gets used.
     *
     * <pre>
     * +--+-- Primates
     *    |  +-- Human
     *    |  `-- Chimp
     *    `-- Mouse
     * </pre>
     *
     * @return the drawing, ending in a line separator; "" for an empty tree
     * @throws FailedConditionCheckException if the tree has more than {@link #MAX_ASCII_EXTERNAL_NODES}
     *             external nodes, or is more than that many nodes deep
     */
    public String toAscii() {
        if ( isEmpty() ) {
            return "";
        }
        checkAsciiSize();
        final StringBuilder sb = new StringBuilder();
        appendAscii( getRoot(), "+--", "   ", sb );
        return sb.toString();
    }

    /**
     * Refuses a tree {@link #toAscii()} cannot usefully draw, counting it afresh.
     * <p>
     * Deliberately NOT {@code getNumberOfExternalNodes()}: that is served from a cache which
     * {@link #setRoot(PhylogenyNode)} does not invalidate, so a tree re-rooted onto a larger one reports the
     * old count and walks straight past the guard -- measured, a two-tip tree given a 5000-tip root drew all
     * 5000 lines. A guard that can be told the wrong size is not a guard.
     * <p>
     * DEPTH is checked for a reason the tip count cannot cover: the drawing recurses once per level, so a
     * chain of unnamed nodes ending in a single tip passes any tip limit and then dies with a
     * StackOverflowError instead of the refusal this method documents (measured at depth 5000). Bounding
     * depth by the same constant keeps the recursion shallower than the tip limit already allows, and needs
     * no second number to justify. The walk itself is iterative, so counting a deep tree cannot overflow
     * while checking whether drawing it would.
     */
    private void checkAsciiSize() {
        final java.util.Deque<PhylogenyNode> nodes = new java.util.ArrayDeque<PhylogenyNode>();
        final java.util.Deque<Integer> depths = new java.util.ArrayDeque<Integer>();
        nodes.push( getRoot() );
        depths.push( Integer.valueOf( 1 ) );
        int tips = 0;
        int deepest = 0;
        while ( !nodes.isEmpty() ) {
            final PhylogenyNode n = nodes.pop();
            final int d = depths.pop().intValue();
            if ( d > deepest ) {
                deepest = d;
            }
            if ( n.isExternal() ) {
                ++tips;
            }
            for( int i = 0; i < n.getNumberOfDescendants(); ++i ) {
                nodes.push( n.getChildNode( i ) );
                depths.push( Integer.valueOf( d + 1 ) );
            }
        }
        if ( tips > MAX_ASCII_EXTERNAL_NODES ) {
            throw new FailedConditionCheckException( "cannot draw a tree of " + tips
                    + " external nodes as ASCII (the limit is " + MAX_ASCII_EXTERNAL_NODES
                    + "): write it to a file instead, e.g. with toNewHampshire()" );
        }
        if ( deepest > MAX_ASCII_EXTERNAL_NODES ) {
            throw new FailedConditionCheckException( "cannot draw a tree " + deepest
                    + " nodes deep as ASCII (the limit is " + MAX_ASCII_EXTERNAL_NODES
                    + "): write it to a file instead, e.g. with toNewHampshire()" );
        }
    }

    /**
     * One line for {@code node} if it has anything to say, then its children.
     *
     * @param pre what this node's own line starts with, the elbow included -- it already carries any elbows
     *            inherited from unnamed ancestors that share this line
     * @param cont what the lines BELOW this node start with: the same width as {@code pre}, with each elbow
     *            replaced by the bar that continues it (or by blanks, where that branch is finished)
     */
    private static void appendAscii( final PhylogenyNode node,
                                     final String pre,
                                     final String cont,
                                     final StringBuilder sb ) {
        // false: a name beats an accession, as the two-argument toNewHampshire does. null: no placeholder --
        // a tip that nothing names draws as its elbow alone rather than as an invented "node7".
        final String label = asciiLabel( node.newHampshireLabel( false, null ) );
        final boolean own_line = node.isExternal() || !ForesterUtil.isEmpty( label );
        if ( own_line ) {
            sb.append( pre );
            if ( !ForesterUtil.isEmpty( label ) ) {
                sb.append( ' ' ).append( label ); // the space belongs to the LABEL, so a nameless tip leaves
            }                                     // no trailing blank for a diff or an editor to complain about
            sb.append( ForesterUtil.LINE_SEPARATOR );
        }
        final int n = node.getNumberOfDescendants();
        for( int i = 0; i < n; ++i ) {
            final boolean last = ( i == ( n - 1 ) );
            // The first child of a node that drew NO line shares that node's line, so it starts from `pre`;
            // every other line in the subtree starts from `cont`.
            appendAscii( node.getChildNode( i ),
                         ( !own_line && ( i == 0 ) ? pre : cont ) + ( last ? "`--" : "+--" ),
                         cont + ( last ? "   " : "|  " ),
                         sb );
        }
    }

    /**
     * A node's name made safe to put on one line of a drawing.
     * <p>
     * A name is free text -- phyloXML {@code <name>} and a joined table cell can both carry a line break or a
     * trailing space -- and appending it raw broke the two things the drawing promises: a newline split one
     * node across two lines, the second with no prefix at all (so it no longer read as a tree), and a
     * trailing space left whitespace at the end of a line. Newick has the same problem and answers it by
     * QUOTING ({@code ForesterUtil.santitizeStringForNH}); a drawing cannot, because the quotes would be in
     * the picture, so control characters become spaces and the end is trimmed.
     */
    private static String asciiLabel( final String label ) {
        if ( ForesterUtil.isEmpty( label ) ) {
            return "";
        }
        final StringBuilder sb = new StringBuilder( label.length() );
        for( int i = 0; i < label.length(); ++i ) {
            final char c = label.charAt( i );
            sb.append( ( ( c == '\n' ) || ( c == '\r' ) || ( c == '\t' ) || Character.isISOControl( c ) ) ? ' '
                    : c );
        }
        int end = sb.length();
        while ( ( end > 0 ) && Character.isWhitespace( sb.charAt( end - 1 ) ) ) {
            --end;
        }
        sb.setLength( end );
        return sb.toString();
    }

    public String toNewHampshire() {
        return toNewHampshire( NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE );
    }

    public String toNewHampshire( final NH_CONVERSION_SUPPORT_VALUE_STYLE nh_conversion_support_style ) {
        try {
            return new PhylogenyWriter().toNewHampshire( this, true, nh_conversion_support_style ).toString();
        }
        catch ( final IOException e ) {
            throw new Error( "this should not have happend: " + e.getMessage() );
        }
    }

    public String toNewHampshireX() {
        try {
            return new PhylogenyWriter().toNewHampshireX( this ).toString();
        }
        catch ( final IOException e ) {
            throw new Error( "this should not have happend: " + e.getMessage() );
        }
    }

    public String toNexus() {
        return toNexus( NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE );
    }

    public String toNexus( final NH_CONVERSION_SUPPORT_VALUE_STYLE svs ) {
        try {
            return new PhylogenyWriter().toNexus( this, svs ).toString();
        }
        catch ( final IOException e ) {
            throw new Error( "this should not have happend: " + e.getMessage() );
        }
    }

    public String toPhyloXML( final int phyloxml_level ) {
        try {
            return new PhylogenyWriter().toPhyloXML( this, phyloxml_level ).toString();
        }
        catch ( final IOException e ) {
            throw new Error( "this should not have happend: " + e.getMessage() );
        }
    }

    // ---------------------------------------------------------
    // Writing of Phylogeny to Strings
    // ---------------------------------------------------------
    /**
     * Converts this Phylogeny to a New Hampshire X (String) representation.
     *
     * @return New Hampshire X (String) representation of this
     * @see #toNewHampshireX()
     */
    @Override
    public String toString() {
        return toNewHampshireX();
    }

    /**
     * Removes the root PhylogenyNode this Phylogeny.
     */
    public void unRoot() throws RuntimeException {
        if ( !isTree() ) {
            throw new FailedConditionCheckException( "Attempt to unroot a phylogeny which is not tree-like." );
        }
        if ( isEmpty() ) {
            return;
        }
        setIndicatorsToZero();
        if ( !isRooted() || ( getNumberOfExternalNodes() <= 1 ) ) {
            return;
        }
        setRooted( false );
        return;
    } // unRoot()

    private HashMap<Long, PhylogenyNode> getIdToNodeMap() {
        return _id_to_node_map;
    }

    /**
     * Return Node by TaxonomyId Olivier CHABROL :
     * olivier.chabrol@univ-provence.fr
     *
     * @param taxonomyID
     *            search taxonomy identifier
     * @param nodes
     *            sublist node to search
     * @return List node with the same taxonomy identifier
     */
    private List<PhylogenyNode> getNodeByTaxonomyID( final String taxonomyID, final List<PhylogenyNode> nodes ) {
        final List<PhylogenyNode> retour = new ArrayList<PhylogenyNode>();
        for( final PhylogenyNode node : nodes ) {
            if ( taxonomyID.equals( PhylogenyMethods.getTaxonomyIdentifier( node ) ) ) {
                retour.add( node );
            }
        }
        return retour;
    }

    /**
     * List all species contains in all leaf under a node Olivier CHABROL :
     * olivier.chabrol@univ-provence.fr
     *
     * @param node
     *            PhylogenyNode whose sub node species are returned
     * @return species contains in all leaf under the param node
     */
    private List<String> getSubNodeTaxonomy( final PhylogenyNode node ) {
        final List<String> taxonomyList = new ArrayList<String>();
        final List<PhylogenyNode> childs = node.getAllExternalDescendants();
        String speciesId = null;
        for( final PhylogenyNode phylogenyNode : childs ) {
            // taxId = new Long(phylogenyNode.getTaxonomyID());
            speciesId = PhylogenyMethods.getTaxonomyIdentifier( phylogenyNode );
            if ( !taxonomyList.contains( speciesId ) ) {
                taxonomyList.add( speciesId );
            }
        }
        return taxonomyList;
    }

    /**
     * Create a map [<PhylogenyNode, List<String>], the list contains the
     * species contains in all leaf under phylogeny node Olivier CHABROL :
     * olivier.chabrol@univ-provence.fr
     *
     * @param node
     *            the tree root node
     * @param map
     *            map to fill
     */
    private void getTaxonomyMap( final PhylogenyNode node, final Map<PhylogenyNode, List<String>> map ) {
        // node is leaf
        if ( node.isExternal() ) {
            return;
        }
        map.put( node, getSubNodeTaxonomy( node ) );
        getTaxonomyMap( node.getChildNode1(), map );
        getTaxonomyMap( node.getChildNode2(), map );
    }

    private boolean isAllowMultipleParents() {
        return _allow_multiple_parents;
    }

    /**
     * Util method to check if all element of a list is contains in the
     * rangeList. Olivier CHABROL : olivier.chabrol@univ-provence.fr
     *
     * @param list
     *            list to be check
     * @param rangeList
     *            the range list to compare
     * @return <code>true</code> if all param list element are contains in param
     *         rangeList, <code>false</code> otherwise.
     */
    private boolean isContains( final List<String> list, final List<String> rangeList ) {
        if ( list.size() > rangeList.size() ) {
            return false;
        }
        String l = null;
        for( final Iterator<String> iterator = list.iterator(); iterator.hasNext(); ) {
            l = iterator.next();
            if ( !rangeList.contains( l ) ) {
                return false;
            }
        }
        return true;
    }

    /**
     * Hashes the ID number of each PhylogenyNode of this Phylogeny to its
     * corresponding PhylogenyNode, in order to make method getNode( id ) run in
     * constant time. Important: The user is responsible for calling this method
     * (again) after this Phylogeny has been changed/created/renumbered.
     */
    private void reHashIdToNodeMap() {
        if ( isEmpty() ) {
            return;
        }
        setIdToNodeMap( new HashMap<Long, PhylogenyNode>() );
        for( final PhylogenyNodeIterator iter = iteratorPreorder(); iter.hasNext(); ) {
            final PhylogenyNode node = iter.next();
            getIdToNodeMap().put( node.getId(), node );
        }
    }

    private void setAllowMultipleParents( final boolean allow_multiple_parents ) {
        _allow_multiple_parents = allow_multiple_parents;
    }
}
