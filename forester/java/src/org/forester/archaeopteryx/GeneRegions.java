// The pure half of the gene track (genome regions): which sequences of a tip are genes, where each row goes.
//
// FORESTER -- software libraries and applications
// for evolutionary biology research and applications.
//
// Copyright (C) 2026 Christian M. Zmasek
// All rights reserved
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
// Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301, USA

package org.forester.archaeopteryx;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Annotation;
import org.forester.phylogeny.data.Sequence;

/**
 * Genome regions -- the model of the gene track, ported from Archaeopteryx.js's forester.js (the block "Genome
 * regions (the gene track)") rule for rule, so that both programs read one file to the same numbers
 * ({@code GeneRegionsTest} holds the numbers of their {@code test/gene_test.js}, computed there by hand).
 * <p>
 * A tip that is a genome can carry (part of) that genome as phyloXML {@code <sequence>} elements: one per gene, each
 * with a {@code <location>} on a contig and its family in an {@code <annotation ref="...">}, plus one record per
 * contig. A location is {@code contig:start-end(+)} -- 1-based, inclusive, the strand optional, split on the LAST
 * colon. A located sequence WITH a strand is a gene; one WITHOUT is the record of the contig itself, which is how
 * the drawing knows where a contig ends. Nothing in the schema changes.
 * <p>
 * Pure: no Swing, no panel state. The drawing is the panel's.
 */
final class GeneRegions {

    /** The backbone reaches this far past the first and last gene, as a share of the span -- unless the contig
     *  record says the contig ends first. */
    static final double          GENE_REGION_PAD = 0.02;
    private static final Pattern LOCATION        = Pattern.compile( "^(.+):(\\d+)-(\\d+)(?:\\(([+-])\\))?$" ); // as the JS: no line break in a contig

    private GeneRegions() {
    }

    /** A parsed {@code <location>}: {@code strand} is '+', '-' or 0 for none (a contig record). */
    static final class Location {

        final String contig;
        final long   start;
        final long   end;
        final char   strand;

        Location( final String contig, final long start, final long end, final char strand ) {
            this.contig = contig;
            this.start = start;
            this.end = end;
            this.strand = strand;
        }
    }

    /** One gene of a region. */
    static final class Gene {

        final int          index;   // among the node's sequences
        final String       contig;
        final long         start;
        final long         end;
        final char         strand;  // '+' or '-'
        final String       symbol;
        final String       gene_name;
        final String       product; // the sequence's name
        final String       accession_source; // null: no accession
        final String       accession_value;
        final List<String> refs;    // annotation refs that have a namespace, in the file's order

        Gene( final int index, final Location loc, final String symbol, final String gene_name, final String product,
              final String accession_source, final String accession_value, final List<String> refs ) {
            this.index = index;
            this.contig = loc.contig;
            this.start = loc.start;
            this.end = loc.end;
            this.strand = loc.strand;
            this.symbol = symbol;
            this.gene_name = gene_name;
            this.product = product;
            this.accession_source = accession_source;
            this.accession_value = accession_value;
            this.refs = refs;
        }

        long length() {
            return ( end - start ) + 1;
        }
    }

    /** The record of a contig: a located sequence without a strand. */
    static final class ContigRecord {

        final String contig;
        final long   start;
        final long   end;
        final String accession_source; // null: no accession
        final String accession_value;
        final String name;

        ContigRecord( final Location loc, final String accession_source, final String accession_value, final String name ) {
            this.contig = loc.contig;
            this.start = loc.start;
            this.end = loc.end;
            this.accession_source = accession_source;
            this.accession_value = accession_value;
            this.name = name;
        }
    }

    /** The region a tip carries: its genes on ONE contig, in position order. */
    static final class Region {

        final String       contig;
        final List<Gene>   genes;
        final ContigRecord record;        // that contig's record, or null
        final long         span_start;
        final long         span_end;
        final int          other_contigs; // genes on other contigs, left out
        final int          contigs;       // contigs that carry a gene

        Region( final String contig, final List<Gene> genes, final ContigRecord record, final long span_start,
                final long span_end, final int other_contigs, final int contigs ) {
            this.contig = contig;
            this.genes = genes;
            this.record = record;
            this.span_start = span_start;
            this.span_end = span_end;
            this.other_contigs = other_contigs;
            this.contigs = contigs;
        }
    }

    // ---- the grammar ---------------------------------------------------------------------------------------

    /** {@code contig:start-end(+)}; null for anything else (a location is free text in phyloXML, and an older file
     *  may say "chromosome 3" there). */
    static Location parseSequenceLocation( final String text ) {
        if ( text == null ) {
            return null;
        }
        final Matcher m = LOCATION.matcher( text.trim() );
        if ( !m.matches() ) {
            return null;
        }
        final long start, end;
        try {
            start = Long.parseLong( m.group( 2 ) );
            end = Long.parseLong( m.group( 3 ) );
        }
        catch ( final NumberFormatException e ) {
            return null; // more digits than a position can have
        }
        // (the JS refuses what is no "safe integer": past 2^53 - 1)
        if ( ( start < 1 ) || ( end < start ) || ( end > 9007199254740991L ) ) {
            return null;
        }
        final String contig = m.group( 1 ).trim();
        if ( contig.isEmpty() ) {
            return null;
        }
        return new Location( contig, start, end, ( m.group( 4 ) == null ) ? 0 : m.group( 4 ).charAt( 0 ) );
    }

    /** The namespace of an annotation ref: "pgfam" of "pgfam:PGF_00019355". A ref without a colon, or with nothing
     *  before it, has none and names no family. */
    static String annotationNamespace( final String ref ) {
        if ( ref == null ) {
            return null;
        }
        final int c = ref.indexOf( ':' );
        return ( c > 0 ) ? ref.substring( 0, c ) : null;
    }

    private static String textOf( final String s ) {
        return ( s == null ) ? "" : s;
    }

    /** A node's located sequences sorted into genes and contig records; {@code ignored[0]} counts the locations that
     *  are not in the grammar. */
    private static void locatedSequences( final PhylogenyNode node, final List<Gene> genes,
                                          final List<ContigRecord> records, final int[] ignored ) {
        if ( ( node == null ) || !node.getNodeData().isHasSequence() ) {
            return;
        }
        final List<Sequence> sequences = node.getNodeData().getSequences();
        for( int i = 0; i < sequences.size(); ++i ) {
            final Sequence s = sequences.get( i );
            if ( ( s == null ) || ( s.getLocation() == null ) || s.getLocation().isEmpty() ) {
                continue;
            }
            final Location loc = parseSequenceLocation( s.getLocation() );
            if ( loc == null ) {
                ++ignored[ 0 ];
                continue;
            }
            String source = null, value = null;
            if ( ( s.getAccession() != null ) && ( s.getAccession().getValue() != null )
                    && !s.getAccession().getValue().isEmpty() ) {
                source = textOf( s.getAccession().getSource() );
                value = s.getAccession().getValue();
            }
            if ( loc.strand == 0 ) {
                records.add( new ContigRecord( loc, source, value, textOf( s.getName() ) ) );
                continue;
            }
            final List<String> refs = new ArrayList<>();
            if ( s.getAnnotations() != null ) {
                for( final Annotation a : s.getAnnotations() ) {
                    if ( ( a != null ) && ( annotationNamespace( a.getRef() ) != null ) ) {
                        refs.add( a.getRef() );
                    }
                }
            }
            genes.add( new Gene( i, loc, textOf( s.getSymbol() ), textOf( s.getGeneName() ), textOf( s.getName() ), source,
                                 value, refs ) );
        }
    }

    /**
     * The region a tip carries: its genes on ONE contig -- the contig with the most genes (ties: the first listed)
     * -- in position order, with that contig's record when there is one, the span of the genes, and how many genes
     * on other contigs were left out. Null for a tip with no genes (a record alone is not a region).
     */
    static Region geneRegionOf( final PhylogenyNode node ) {
        final List<Gene> found = new ArrayList<>();
        final List<ContigRecord> records = new ArrayList<>();
        locatedSequences( node, found, records, new int[ 1 ] );
        if ( found.isEmpty() ) {
            return null;
        }
        final Map<String, Integer> counts = new LinkedHashMap<>();
        for( final Gene g : found ) {
            counts.merge( g.contig, 1, Integer::sum );
        }
        String contig = null;
        int best = 0;
        for( final Map.Entry<String, Integer> e : counts.entrySet() ) {
            if ( e.getValue() > best ) {
                best = e.getValue();
                contig = e.getKey();
            }
        }
        final List<Gene> genes = new ArrayList<>();
        for( final Gene g : found ) {
            if ( g.contig.equals( contig ) ) {
                genes.add( g );
            }
        }
        genes.sort( ( a, b ) -> ( a.start != b.start ) ? Long.compare( a.start, b.start )
                : ( ( a.end != b.end ) ? Long.compare( a.end, b.end ) : Integer.compare( a.index, b.index ) ) );
        ContigRecord record = null;
        for( final ContigRecord r : records ) {
            if ( r.contig.equals( contig ) ) {
                record = r;
                break;
            }
        }
        long span_end = genes.get( 0 ).end;
        for( final Gene g : genes ) {
            span_end = Math.max( span_end, g.end );
        }
        return new Region( contig, Collections.unmodifiableList( genes ), record, genes.get( 0 ).start, span_end,
                           found.size() - genes.size(), counts.size() );
    }

    /** The tree's gene facts over the tips given: { tips with a region, genes drawn, genes on other contigs left
     *  out, the longest span, locations not in the grammar }. */
    static long[] geneRegionStats( final List<PhylogenyNode> tips ) {
        final long[] stats = new long[ 5 ];
        for( final PhylogenyNode n : tips ) {
            final int[] ignored = new int[ 1 ];
            locatedSequences( n, new ArrayList<>(), new ArrayList<>(), ignored );
            stats[ 4 ] += ignored[ 0 ];
            final Region r = geneRegionOf( n );
            if ( r == null ) {
                continue;
            }
            ++stats[ 0 ];
            stats[ 1 ] += r.genes.size();
            stats[ 2 ] += r.other_contigs;
            stats[ 3 ] = Math.max( stats[ 3 ], ( r.span_end - r.span_start ) + 1 );
        }
        return stats;
    }

    /**
     * Whether the tips make a tree of GENOMES: some tip carries a region of TWO genes or more (a gene-family tree
     * whose tips each locate their one gene is not one).
     */
    static boolean hasGenomeRegions( final List<PhylogenyNode> tips ) {
        for( final PhylogenyNode n : tips ) {
            final Region r = geneRegionOf( n );
            if ( ( r != null ) && ( r.genes.size() >= 2 ) ) {
                return true;
            }
        }
        return false;
    }

    // ---- families and the anchor ---------------------------------------------------------------------------

    /** A family namespace and how many genes carry it. */
    static final class NamespaceCount {

        final String ns;
        final int    genes;

        NamespaceCount( final String ns, final int genes ) {
            this.ns = ns;
            this.genes = genes;
        }
    }

    /** The family namespaces the genes carry, most-used first (ties by code unit): a BV-BRC export has both pgfam
     *  and plfam on every gene, and the track colours by ONE of them. Null entries are regionless tips. */
    static List<NamespaceCount> geneFamilyNamespaces( final List<Region> regions ) {
        final Map<String, Integer> counts = new LinkedHashMap<>();
        for( final Region r : regions ) {
            if ( r == null ) {
                continue;
            }
            for( final Gene g : r.genes ) {
                final Set<String> seen = new HashSet<>();
                for( final String ref : g.refs ) {
                    final String ns = annotationNamespace( ref );
                    if ( ( ns != null ) && seen.add( ns ) ) {
                        counts.merge( ns, 1, Integer::sum );
                    }
                }
            }
        }
        final List<NamespaceCount> out = new ArrayList<>();
        for( final Map.Entry<String, Integer> e : counts.entrySet() ) {
            out.add( new NamespaceCount( e.getKey(), e.getValue() ) );
        }
        out.sort( ( a, b ) -> ( a.genes != b.genes ) ? Integer.compare( b.genes, a.genes ) : a.ns.compareTo( b.ns ) );
        return out;
    }

    /** A gene's family in a namespace: its first annotation ref there, in full ("pgfam:PGF_00019355"), or null. */
    static String geneFamilyOf( final Gene gene, final String ns ) {
        if ( ( ns == null ) || ns.isEmpty() ) {
            return null;
        }
        for( final String ref : gene.refs ) {
            if ( ns.equals( annotationNamespace( ref ) ) ) {
                return ref;
            }
        }
        return null;
    }

    /** A family that could anchor the rows. */
    static final class AnchorCandidate {

        final String family;
        int          single;  // regions carrying it exactly once (where it CAN anchor)
        int          tips;    // regions carrying it at all
        final String product; // of the first gene met, for a control's label
        final String symbol;

        AnchorCandidate( final String family, final String product, final String symbol ) {
            this.family = family;
            this.product = product;
            this.symbol = symbol;
        }
    }

    /** Which families could anchor the rows: most single-copy regions first, ties by code unit. */
    static List<AnchorCandidate> geneAnchorCandidates( final List<Region> regions, final String ns ) {
        final Map<String, AnchorCandidate> fams = new LinkedHashMap<>();
        for( final Region r : regions ) {
            if ( r == null ) {
                continue;
            }
            final Map<String, Integer> here = new LinkedHashMap<>();
            for( final Gene g : r.genes ) {
                final String fam = geneFamilyOf( g, ns );
                if ( fam == null ) {
                    continue;
                }
                here.merge( fam, 1, Integer::sum );
                fams.putIfAbsent( fam, new AnchorCandidate( fam, g.product, g.symbol ) );
            }
            for( final Map.Entry<String, Integer> e : here.entrySet() ) {
                final AnchorCandidate f = fams.get( e.getKey() );
                ++f.tips;
                if ( e.getValue() == 1 ) {
                    ++f.single;
                }
            }
        }
        final List<AnchorCandidate> out = new ArrayList<>( fams.values() );
        out.sort( ( a, b ) -> ( a.single != b.single ) ? Integer.compare( b.single, a.single ) : a.family.compareTo( b.family ) );
        return out;
    }

    /** The anchor a tree opens with: the family single-copy in the most regions, provided that is at least half of
     *  them. Otherwise null, and the rows are left-aligned. */
    static String geneDefaultAnchor( final List<Region> regions, final String ns ) {
        int n = 0;
        for( final Region r : regions ) {
            if ( r != null ) {
                ++n;
            }
        }
        final List<AnchorCandidate> c = geneAnchorCandidates( regions, ns );
        return ( !c.isEmpty() && ( c.get( 0 ).single > 0 ) && ( ( c.get( 0 ).single * 2 ) >= n ) ) ? c.get( 0 ).family : null;
    }

    // ---- the rows ------------------------------------------------------------------------------------------

    /** A gene placed on the shared coordinate (base pairs). */
    static final class PlacedGene {

        final Gene   gene;
        final double x0;
        final double x1;
        final int    dir;  // +1 points right, -1 left
        int          lane; // 0 or 1

        PlacedGene( final Gene gene, final double x0, final double x1, final int dir ) {
            this.gene = gene;
            this.x0 = x0;
            this.x1 = x1;
            this.dir = dir;
        }
    }

    /** One row on the shared coordinate. */
    static final class Row {

        final Region           region;
        final double           backbone_x0;
        final double           backbone_x1;
        final boolean          cap_left;  // the contig ends here
        final boolean          cap_right;
        final boolean          anchored;
        final boolean          flip;
        final int              lanes;     // 1 or 2
        final List<PlacedGene> genes;     // left to right

        Row( final Region region, final double x0, final double x1, final boolean cap_left, final boolean cap_right,
             final boolean anchored, final boolean flip, final int lanes, final List<PlacedGene> genes ) {
            this.region = region;
            this.backbone_x0 = x0;
            this.backbone_x1 = x1;
            this.cap_left = cap_left;
            this.cap_right = cap_right;
            this.anchored = anchored;
            this.flip = flip;
            this.lanes = lanes;
            this.genes = genes;
        }
    }

    /** The rows (null where a tip has no region) and the extent over all of them ({@code has_extent} false when
     *  there is no row). */
    static final class TrackRows {

        final List<Row> rows;
        final boolean   has_extent;
        final double    min;
        final double    max;

        TrackRows( final List<Row> rows, final boolean has_extent, final double min, final double max ) {
            this.rows = rows;
            this.has_extent = has_extent;
            this.min = min;
            this.max = max;
        }
    }

    /**
     * Every row onto one shared coordinate, in base pairs. A row whose anchor family occurs exactly once puts that
     * gene's midpoint at 0 and, when the gene is on the minus strand, is MIRRORED so the anchor points right and the
     * neighbours flip with it. Any other row -- no anchor, no such gene, two of them -- is left-aligned at the
     * leftmost edge of the anchored rows (at 0 when there are none). Overlapping genes take a second lane.
     *
     * @param regions per displayed tip, in display order, null where a tip has none
     */
    static TrackRows geneTrackRows( final List<Region> regions, final String anchor, final String ns ) {
        final int n = regions.size();
        final double[] b0 = new double[ n ], b1 = new double[ n ], origin = new double[ n ];
        final boolean[] cap_start = new boolean[ n ], cap_end = new boolean[ n ], anchored = new boolean[ n ], flip = new boolean[ n ];
        for( int i = 0; i < n; ++i ) {
            final Region region = regions.get( i );
            if ( region == null ) {
                continue;
            }
            final double pad = GENE_REGION_PAD * ( ( region.span_end - region.span_start ) + 1 );
            b0[ i ] = region.span_start - pad;
            b1[ i ] = region.span_end + pad;
            if ( region.record != null ) {
                if ( b0[ i ] <= region.record.start ) {
                    b0[ i ] = region.record.start;
                    cap_start[ i ] = true;
                }
                if ( b1[ i ] >= region.record.end ) {
                    b1[ i ] = region.record.end;
                    cap_end[ i ] = true;
                }
            }
            Gene the_anchor = null;
            int anchors = 0;
            if ( ( anchor != null ) && !anchor.isEmpty() ) {
                for( final Gene g : region.genes ) {
                    if ( anchor.equals( geneFamilyOf( g, ns ) ) ) {
                        ++anchors;
                        the_anchor = g;
                    }
                }
            }
            anchored[ i ] = anchors == 1;
            flip[ i ] = anchored[ i ] && ( the_anchor.strand == '-' );
            if ( anchored[ i ] ) {
                origin[ i ] = ( the_anchor.start + the_anchor.end ) / 2.0;
            }
        }
        final Row[] out = new Row[ n ];
        final double[] extent = { Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY };
        for( int i = 0; i < n; ++i ) {
            if ( ( regions.get( i ) != null ) && anchored[ i ] ) {
                out[ i ] = place( regions.get( i ), b0[ i ], b1[ i ], cap_start[ i ], cap_end[ i ], true, flip[ i ], origin[ i ], extent );
            }
        }
        final double left = Double.isInfinite( extent[ 0 ] ) ? 0 : extent[ 0 ];
        for( int i = 0; i < n; ++i ) {
            if ( ( regions.get( i ) != null ) && !anchored[ i ] ) {
                // its backbone starts at the left edge
                out[ i ] = place( regions.get( i ), b0[ i ], b1[ i ], cap_start[ i ], cap_end[ i ], false, false, b0[ i ] - left, extent );
            }
        }
        final List<Row> rows = new ArrayList<>( n );
        for( final Row r : out ) {
            rows.add( r );
        }
        final boolean has = !Double.isInfinite( extent[ 0 ] );
        return new TrackRows( rows, has, has ? extent[ 0 ] : 0, has ? extent[ 1 ] : 0 );
    }

    private static Row place( final Region region, final double b0, final double b1, final boolean cap_start,
                              final boolean cap_end, final boolean anchored, final boolean flip, final double o,
                              final double[] extent ) {
        final double x0 = flip ? ( o - b1 ) : ( b0 - o );
        final double x1 = flip ? ( o - b0 ) : ( b1 - o );
        final List<PlacedGene> genes = new ArrayList<>();
        for( final Gene g : region.genes ) {
            final int dir = ( g.strand == '+' ) ? 1 : -1;
            genes.add( new PlacedGene( g, flip ? ( o - g.end ) : ( g.start - o ), flip ? ( o - g.start ) : ( g.end - o ),
                                       flip ? -dir : dir ) );
        }
        genes.sort( ( p, q ) -> ( p.x0 != q.x0 ) ? Double.compare( p.x0, q.x0 ) : Double.compare( p.x1, q.x1 ) );
        // greedy lanes: the first lane that is free, else the one that frees first; two lanes at most
        final double[] ends = { Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY };
        boolean second = false;
        for( final PlacedGene g : genes ) {
            g.lane = ( g.x0 >= ends[ 0 ] ) ? 0 : ( ( g.x0 >= ends[ 1 ] ) ? 1 : ( ( ends[ 0 ] <= ends[ 1 ] ) ? 0 : 1 ) );
            ends[ g.lane ] = Math.max( ends[ g.lane ], g.x1 );
            second |= g.lane == 1;
        }
        extent[ 0 ] = Math.min( extent[ 0 ], x0 );
        extent[ 1 ] = Math.max( extent[ 1 ], x1 );
        return new Row( region, x0, x1, flip ? cap_end : cap_start, flip ? cap_start : cap_end, anchored, flip, second ? 2 : 1,
                        Collections.unmodifiableList( genes ) );
    }

    /** A position of the shared coordinate in pixels: the track starts at {@code start}, {@code f} px per base
     *  pair, {@code min} the extent's left edge. */
    static double px( final double x, final double start, final double f, final double min ) {
        return start + ( ( x - min ) * f );
    }

    // ---- families, the legend ------------------------------------------------------------------------------

    /** A legend row: a family shared over the regions. */
    static final class FamilyRow {

        final String family;
        final int    tips;
        final int    genes;
        final String product; // the commonest among its genes
        final String symbol;

        FamilyRow( final String family, final int tips, final int genes, final String product, final String symbol ) {
            this.family = family;
            this.tips = tips;
            this.genes = genes;
            this.product = product;
            this.symbol = symbol;
        }
    }

    /** {@link #geneFamilySummary}'s result. */
    static final class FamilySummary {

        final List<String>    names;      // the shared families, by code unit (the palette's order)
        final List<FamilyRow> legend;     // ...in first-appearance order
        final int             singletons; // drawn genes of a family that is not shared
        final int             unfamilied; // drawn genes with no family in the namespace

        FamilySummary( final List<String> names, final List<FamilyRow> legend, final int singletons, final int unfamilied ) {
            this.names = names;
            this.legend = legend;
            this.singletons = singletons;
            this.unfamilied = unfamilied;
        }
    }

    /**
     * The families over the regions given (display order): the SHARED ones -- in two regions or more, or, when
     * {@code shared} is given, the ones in it -- sorted by code unit, the legend rows in first-appearance order,
     * and how many drawn genes are singletons or carry no family. A view passes the TREE's shared families, so a
     * family shown once in a subtree keeps the colour it has on the tree.
     */
    static FamilySummary geneFamilySummary( final List<Region> regions, final String ns, final Set<String> shared ) {
        final Map<String, int[]> counts = new LinkedHashMap<>(); // family -> { tips, genes }
        final Map<String, Map<String, Integer>> products = new LinkedHashMap<>(), symbols = new LinkedHashMap<>();
        int unfamilied = 0;
        for( final Region r : regions ) {
            if ( r == null ) {
                continue;
            }
            final Set<String> here = new HashSet<>();
            for( final Gene g : r.genes ) {
                final String fam = geneFamilyOf( g, ns );
                if ( fam == null ) {
                    ++unfamilied;
                    continue;
                }
                ++counts.computeIfAbsent( fam, k -> new int[ 2 ] )[ 1 ];
                if ( !g.product.isEmpty() ) {
                    products.computeIfAbsent( fam, k -> new LinkedHashMap<>() ).merge( g.product, 1, Integer::sum );
                }
                if ( !g.symbol.isEmpty() ) {
                    symbols.computeIfAbsent( fam, k -> new LinkedHashMap<>() ).merge( g.symbol, 1, Integer::sum );
                }
                here.add( fam );
            }
            for( final String fam : here ) {
                ++counts.get( fam )[ 0 ];
            }
        }
        final List<String> names = new ArrayList<>();
        final List<FamilyRow> legend = new ArrayList<>();
        int singles = 0;
        for( final Map.Entry<String, int[]> e : counts.entrySet() ) {
            final String fam = e.getKey();
            if ( ( shared != null ) ? !shared.contains( fam ) : ( e.getValue()[ 0 ] < 2 ) ) {
                singles += e.getValue()[ 1 ];
                continue;
            }
            names.add( fam );
            legend.add( new FamilyRow( fam, e.getValue()[ 0 ], e.getValue()[ 1 ], commonest( products.get( fam ) ),
                                       commonest( symbols.get( fam ) ) ) );
        }
        Collections.sort( names );
        return new FamilySummary( names, legend, singles, unfamilied );
    }

    /** The text met most often (the first to reach the top count wins a tie), or "". */
    private static String commonest( final Map<String, Integer> m ) {
        String best = "";
        int n = 0;
        if ( m != null ) {
            for( final Map.Entry<String, Integer> e : m.entrySet() ) {
                if ( e.getValue() > n ) {
                    n = e.getValue();
                    best = e.getKey();
                }
            }
        }
        return best;
    }

    /** A location as a readout shows it. */
    static String geneLocationText( final Gene gene ) {
        return gene.contig + ":" + gene.start + "-" + gene.end + "(" + gene.strand + ")";
    }

    /**
     * The track's own scale bar: a round number of base pairs -- 1, 2 or 5 times a power of ten -- about
     * {@code target_px} long, labelled in kb from 1000 up. Null when the scale is unusable.
     *
     * @return { base pairs, pixels } and the label, or null
     */
    static Object[] geneScaleBar( final double px_per_bp, final double target_px ) {
        if ( !( px_per_bp > 0 ) || Double.isInfinite( px_per_bp ) ) {
            return null;
        }
        final double raw = ( ( target_px > 0 ) ? target_px : 100 ) / px_per_bp;
        final double k = Math.floor( Math.log10( raw ) );
        final double base = raw / Math.pow( 10, k );
        final double nice = ( base < 1.5 ) ? 1 : ( ( base < 3.5 ) ? 2 : ( ( base < 7.5 ) ? 5 : 10 ) );
        final double bp = new java.math.BigDecimal( nice * Math.pow( 10, k ) )
                .round( new java.math.MathContext( 2 ) ).doubleValue();
        final String label = ( bp >= 1000 ) ? ( number( bp / 1000 ) + " kb" ) : ( number( bp ) + " bp" );
        return new Object[] { Double.valueOf( bp ), Double.valueOf( bp * px_per_bp ), label };
    }

    private static String number( final double v ) {
        return ( v == Math.rint( v ) ) ? Long.toString( (long) v ) : Double.toString( v );
    }
}
