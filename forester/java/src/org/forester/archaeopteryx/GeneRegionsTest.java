// Tests for the pure half of the gene track (genome regions).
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

import java.io.File;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.forester.archaeopteryx.GeneRegions.AnchorCandidate;
import org.forester.archaeopteryx.GeneRegions.FamilySummary;
import org.forester.archaeopteryx.GeneRegions.Gene;
import org.forester.archaeopteryx.GeneRegions.Location;
import org.forester.archaeopteryx.GeneRegions.NamespaceCount;
import org.forester.archaeopteryx.GeneRegions.PlacedGene;
import org.forester.archaeopteryx.GeneRegions.Region;
import org.forester.archaeopteryx.GeneRegions.Row;
import org.forester.archaeopteryx.GeneRegions.TrackRows;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;

/**
 * The gene track's model ({@link GeneRegions}) against the numbers of Archaeopteryx.js's {@code test/gene_test.js}:
 * the location grammar, which sequences are genes and which the contig record, the anchor, the mapping of every row
 * onto one shared coordinate (the flip, the lanes, the contig ends), the families and the legend rows, the scale bar.
 * <p>
 * The fixture, {@code forester/test_data/gene_contract/genome_regions.xml}, is the JS's
 * {@code test/data/genome_regions.xml} -- twelve synthetic genomes, one row per rule -- with {@code <symbol>} moved
 * in front of {@code <accession>} in each {@code <sequence>}, the order the phyloXML schema asks for (the JS file as
 * written is refused by this program's validating reader; told to the JS session, 2026-12-04). Every number here was
 * computed BY HAND there, from the layout the fixture's generator describes (gene k of the canonical order at
 * 1001 + 1100 k, 1000 bp long; F the middle gene), not read off either program.
 * <p>
 * Headless.
 */
public final class GeneRegionsTest {

    private static final String FIXTURE = "forester/test_data/gene_contract/genome_regions.xml";

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "GeneRegions: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        try {
            final Phylogeny t = FigureRenderer.readTrees( new File( System.getProperty( "user.dir" ), FIXTURE ) )[ 0 ];
            final List<PhylogenyNode> tips = t.getExternalNodes();
            final List<Region> regions = new ArrayList<>();
            final Map<String, Integer> index = new HashMap<>();
            for( int i = 0; i < tips.size(); ++i ) {
                regions.add( GeneRegions.geneRegionOf( tips.get( i ) ) );
                index.put( tips.get( i ).getName().substring( tips.get( i ).getName().length() - 2 ), i );
            }
            boolean ok = grammar();
            ok &= regions( tips, regions, index );
            ok &= anchor( regions );
            ok &= rowsAnchored( regions, index );
            ok &= rowsUnanchored( regions, index );
            ok &= summary( regions );
            ok &= scaleBar();
            return ok;
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    // ---- the grammar ----------------------------------------------------------------------------------------

    private static boolean grammar() {
        boolean ok = true;
        final Location a = GeneRegions.parseSequenceLocation( "NC_003317.1:1055720-1057636(-)" );
        ok &= ck( ( a != null ) && a.contig.equals( "NC_003317.1" ) && ( a.start == 1055720 ) && ( a.end == 1057636 )
                && ( a.strand == '-' ), "a gene's location" );
        final Location r = GeneRegions.parseSequenceLocation( "  ctg01:1-50000 " );
        ok &= ck( ( r != null ) && r.contig.equals( "ctg01" ) && ( r.start == 1 ) && ( r.end == 50000 ) && ( r.strand == 0 ),
                  "a record (no strand), with whitespace around it" );
        final Location c = GeneRegions.parseSequenceLocation( "gi|123:456:10-20(+)" );
        ok &= ck( ( c != null ) && c.contig.equals( "gi|123:456" ) && ( c.start == 10 ) && ( c.end == 20 ),
                  "split on the LAST colon" );
        final Location one = GeneRegions.parseSequenceLocation( "x:7-7(+)" );
        ok &= ck( ( one != null ) && ( one.start == 7 ) && ( one.end == 7 ), "a one-base gene" );
        for( final String bad : new String[] { "x:3-2(+)", "x:0-5(+)", ":1-2(+)", "1-2", "plasmid pX", "x:1-2(*)", "x:1-2(+",
                "x:1..2(+)", "x:a-b", "x: 1-2", "", null, "x:1-99999999999999999999(+)", "two\nlines:1-2(+)" } ) {
            ok &= ck( GeneRegions.parseSequenceLocation( bad ) == null, "must be refused: " + bad );
        }
        ok &= ck( "pgfam".equals( GeneRegions.annotationNamespace( "pgfam:PGF_00019355" ) )
                && ( GeneRegions.annotationNamespace( "nocolon" ) == null ) && ( GeneRegions.annotationNamespace( ":x" ) == null )
                && ( GeneRegions.annotationNamespace( null ) == null ), "namespaces" );
        return ok;
    }

    // ---- the regions ----------------------------------------------------------------------------------------

    private static boolean regions( final List<PhylogenyNode> tips, final List<Region> regions,
                                    final Map<String, Integer> index ) {
        boolean ok = ck( tips.size() == 12, "the fixture has twelve genomes: " + tips.size() );
        // S01: eleven genes in position order on ctg01, its record, span 1001..13000
        final Region s01 = regions.get( index.get( "01" ) );
        ok &= ck( ( s01 != null ) && s01.contig.equals( "ctg01" ) && ( s01.genes.size() == 11 ) && ( s01.other_contigs == 0 )
                && ( s01.contigs == 1 ), "S01 region" );
        ok &= ck( ( s01.record != null ) && ( s01.record.start == 1 ) && ( s01.record.end == 50000 )
                && "NZ_SYN01000001.1".equals( s01.record.accession_value )
                && s01.record.name.equals( "Synthobacter sp. S01 chromosome" ), "S01 record" );
        ok &= ck( ( s01.span_start == 1001 ) && ( s01.span_end == 13000 ), "S01 span " + s01.span_start + ".." + s01.span_end );
        final Gene f = s01.genes.get( 5 );
        ok &= ck( f.symbol.equals( "synF" ) && f.product.equals( "Molecular chaperone" ) && ( f.start == 6501 ) && ( f.end == 7500 )
                && ( f.strand == '+' ) && ( f.length() == 1000 ) && "BV-BRC".equals( f.accession_source )
                && "fig|1000.1.peg.6".equals( f.accession_value ) && String.join( " ", f.refs ).equals( "fam:F006 plf:P005" ),
                  "S01 gene F: " + f.symbol + " " + f.refs );
        ok &= ck( "fam:F006".equals( GeneRegions.geneFamilyOf( f, "fam" ) ) && "plf:P005".equals( GeneRegions.geneFamilyOf( f, "plf" ) )
                && ( GeneRegions.geneFamilyOf( f, "pgfam" ) == null ) && ( GeneRegions.geneFamilyOf( f, null ) == null ),
                  "family lookup" );
        ok &= ck( GeneRegions.geneLocationText( f ).equals( "ctg01:6501-7500(+)" ), "location text" );
        // the record is NOT a gene, and a tip with no sequences has no region
        ok &= ck( regions.get( index.get( "04" ) ) == null, "S04 has no region" );
        // S06 lists its genes A..K, which lie in DECREASING position: sorted by start K comes first
        final Region s06 = regions.get( index.get( "06" ) );
        ok &= ck( s06.genes.get( 0 ).symbol.equals( "synK" ) && s06.genes.get( 10 ).symbol.equals( "synA" )
                && s06.genes.get( 5 ).symbol.equals( "synF" ) && ( s06.genes.get( 5 ).start == 6501 )
                && ( s06.genes.get( 5 ).strand == '-' ), "S06 order" );
        // S10 has two contigs: the one with more genes is drawn, the five on the other counted
        final Region s10 = regions.get( index.get( "10" ) );
        ok &= ck( s10.contig.equals( "ctg10a" ) && ( s10.genes.size() == 6 ) && ( s10.other_contigs == 5 ) && ( s10.contigs == 2 )
                && ( s10.record != null ) && ( s10.record.end == 50000 ), "S10: " + s10.contig + " " + s10.genes.size() );
        final Region s07 = regions.get( index.get( "07" ) );
        ok &= ck( ( s07.record == null ) && ( s07.genes.size() == 10 ) && ( s07.span_start == 1001 ) && ( s07.span_end == 11900 ),
                  "S07" );
        // S12 carries a location that is prose: ignored
        final Region s12 = regions.get( index.get( "12" ) );
        ok &= ck( ( s12.genes.size() == 12 ) && ( s12.span_end == 14100 ), "S12" );
        final Region s08 = regions.get( index.get( "08" ) );
        final Gene y = s08.genes.get( 5 );
        ok &= ck( ( s08.genes.size() == 13 ) && y.product.equals( "Hypothetical protein" ) && y.symbol.isEmpty() && y.refs.isEmpty()
                && ( y.strand == '-' ) && ( GeneRegions.geneFamilyOf( y, "fam" ) == null ) && ( y.accession_value == null ),
                  "S08 Y" );
        final long[] st = GeneRegions.geneRegionStats( tips );
        ok &= ck( ( st[ 0 ] == 11 ) && ( st[ 1 ] == 116 ) && ( st[ 2 ] == 5 ) && ( st[ 3 ] == 13100 ) && ( st[ 4 ] == 1 ),
                  "stats: " + java.util.Arrays.toString( st ) );
        ok &= ck( GeneRegions.hasGenomeRegions( tips ), "a tree of genomes" );
        // a tree without any claims nothing; a gene-family tree whose tips each locate their ONE gene is no tree of
        // genomes (though each tip has a region of one)
        final List<PhylogenyNode> plain = new ArrayList<>();
        plain.add( new PhylogenyNode() );
        ok &= ck( !GeneRegions.hasGenomeRegions( plain ) && ( GeneRegions.geneRegionStats( plain )[ 0 ] == 0 ), "a plain tree" );
        final List<PhylogenyNode> family = new ArrayList<>();
        for( final String loc : new String[] { "chr1:10-20(+)", "chr2:5-9(-)" } ) {
            final PhylogenyNode n = new PhylogenyNode();
            final org.forester.phylogeny.data.Sequence s = new org.forester.phylogeny.data.Sequence();
            s.setName( "p" );
            s.setLocation( loc );
            n.getNodeData().addSequence( s );
            family.add( n );
        }
        ok &= ck( !GeneRegions.hasGenomeRegions( family ) && ( GeneRegions.geneRegionStats( family )[ 0 ] == 2 ),
                  "a gene-family tree" );
        // two contigs with as many genes each: the one listed FIRST is the region
        final Region tie = GeneRegions.geneRegionOf( genome( "late:10-20(+) x:a", "early:10-20(+) x:b", "late:30-40(-) x:c",
                                                             "early:30-40(+) x:d" ) );
        ok &= ck( tie.contig.equals( "late" ) && ( tie.genes.size() == 2 ) && ( tie.other_contigs == 2 ) && ( tie.contigs == 2 ),
                  "a tie between contigs goes to the first listed: " + tie.contig );
        // NO anchor when the best family is single-copy in under half the regions: x:a is single in one genome of
        // three (doubled in the second, absent from the third); in one of two it anchors
        final List<Region> three = new ArrayList<>();
        three.add( GeneRegions.geneRegionOf( genome( "c:10-20(+) x:a", "c:30-40(+) x:b" ) ) );
        three.add( GeneRegions.geneRegionOf( genome( "c:10-20(+) x:a", "c:30-40(+) x:a" ) ) );
        three.add( GeneRegions.geneRegionOf( genome( "c:10-20(+) x:c", "c:30-40(+) x:c" ) ) );
        ok &= ck( GeneRegions.geneDefaultAnchor( three, "x" ) == null, "single-copy in one genome of three: no anchor, got "
                + GeneRegions.geneDefaultAnchor( three, "x" ) );
        ok &= ck( "x:a".equals( GeneRegions.geneDefaultAnchor( three.subList( 0, 2 ), "x" ) ), "single-copy in one of two anchors: "
                + GeneRegions.geneDefaultAnchor( three.subList( 0, 2 ), "x" ) );
        return ok;
    }

    // ---- families and the anchor ----------------------------------------------------------------------------

    private static boolean anchor( final List<Region> regions ) {
        boolean ok = true;
        final List<NamespaceCount> ns = GeneRegions.geneFamilyNamespaces( regions );
        // every drawn gene but Y carries fam (115); X and Y carry no plf (114)
        ok &= ck( ( ns.size() == 2 ) && ns.get( 0 ).ns.equals( "fam" ) && ( ns.get( 0 ).genes == 115 ) && ns.get( 1 ).ns.equals( "plf" )
                && ( ns.get( 1 ).genes == 114 ), "namespaces" );
        final List<AnchorCandidate> c = GeneRegions.geneAnchorCandidates( regions, "fam" );
        // F is single-copy in all eleven regions; every other core family misses or doubles somewhere
        ok &= ck( c.get( 0 ).family.equals( "fam:F006" ) && ( c.get( 0 ).single == 11 ) && ( c.get( 0 ).tips == 11 )
                && c.get( 0 ).product.equals( "Molecular chaperone" ) && c.get( 0 ).symbol.equals( "synF" ), "top candidate" );
        final Map<String, AnchorCandidate> by = new HashMap<>();
        for( final AnchorCandidate x : c ) {
            by.put( x.family, x );
        }
        // A: absent in S09 and doubled in S12 -> single in 9 of its 10 regions
        ok &= ck( ( by.get( "fam:F001" ).single == 9 ) && ( by.get( "fam:F001" ).tips == 10 ) && ( by.get( "fam:F005" ).single == 10 )
                && ( by.get( "fam:F005" ).tips == 11 ) && ( by.get( "fam:F004" ).single == 10 ) && ( by.get( "fam:F004" ).tips == 10 )
                && ( by.get( "fam:F002" ).single == 10 ) && ( by.get( "fam:F007" ).single == 10 ) && ( by.get( "fam:F007" ).tips == 10 )
                && ( by.get( "fam:F099" ).single == 1 ) && ( by.get( "fam:F099" ).tips == 1 ), "candidate counts" );
        // the rest are tied at ten and sort by code unit; A (nine) and X (one) follow
        ok &= ck( c.get( 1 ).family.equals( "fam:F002" ) && c.get( 2 ).family.equals( "fam:F003" )
                && c.get( c.size() - 2 ).family.equals( "fam:F001" ) && c.get( c.size() - 1 ).family.equals( "fam:F099" ),
                  "tie order" );
        ok &= ck( "fam:F006".equals( GeneRegions.geneDefaultAnchor( regions, "fam" ) ), "default anchor" );
        // under plf, A and B share P001, so P005 (F) anchors
        ok &= ck( "plf:P005".equals( GeneRegions.geneDefaultAnchor( regions, "plf" ) ), "plf anchor" );
        final List<Region> few = new ArrayList<>();
        for( final Region r : regions ) {
            boolean has_x = false;
            if ( r != null ) {
                for( final Gene g : r.genes ) {
                    has_x |= g.symbol.equals( "intX" );
                }
            }
            few.add( has_x ? r : null );
        }
        // one region: every family is single there, the first by code unit anchors
        ok &= ck( "fam:F001".equals( GeneRegions.geneDefaultAnchor( few, "fam" ) ), "one region anchors on its first family" );
        final List<Region> none = new ArrayList<>();
        none.add( null );
        none.add( null );
        ok &= ck( ( GeneRegions.geneDefaultAnchor( none, "fam" ) == null )
                && ( GeneRegions.geneDefaultAnchor( new ArrayList<>(), "fam" ) == null )
                && ( GeneRegions.geneDefaultAnchor( regions, "nothing" ) == null ), "nothing to anchor on" );
        return ok;
    }

    // ---- the rows -------------------------------------------------------------------------------------------

    private static boolean rowsAnchored( final List<Region> regions, final Map<String, Integer> index ) {
        boolean ok = true;
        final TrackRows res = GeneRegions.geneTrackRows( regions, "fam:F006", "fam" );
        ok &= ck( ( res.rows.size() == 12 ) && ( res.rows.get( index.get( "04" ) ) == null ), "twelve rows, S04's none" );
        // S01's midpoint 7000.5 goes to 0, its backbone (span padded by 2% = 240, inside the record) runs
        // -6239.5 .. 6239.5
        final Row s01 = res.rows.get( index.get( "01" ) );
        ok &= ck( s01.anchored && !s01.flip && ( s01.lanes == 1 ) && !s01.cap_left && !s01.cap_right
                && near( s01.backbone_x0, -6239.5 ) && near( s01.backbone_x1, 6239.5 ), "S01 row" );
        final PlacedGene a = s01.genes.get( 0 ), f = s01.genes.get( 5 ), k = s01.genes.get( 10 );
        ok &= ck( a.gene.symbol.equals( "synA" ) && near( a.x0, -5999.5 ) && near( a.x1, -5000.5 ) && ( a.dir == 1 ) && ( a.lane == 0 )
                && near( f.x0, -499.5 ) && near( f.x1, 499.5 ) && near( k.x0, 5000.5 ) && near( k.x1, 5999.5 ), "S01 genes" );
        // S06 is the same region on the minus strand and, flipped, lands on exactly S01's numbers
        final Row s06 = res.rows.get( index.get( "06" ) );
        ok &= ck( s06.anchored && s06.flip && near( s06.backbone_x0, -6239.5 ) && near( s06.backbone_x1, 6239.5 ), "S06 row" );
        for( int i = 0; i < 11; ++i ) {
            final PlacedGene p = s01.genes.get( i ), q = s06.genes.get( i );
            ok &= ck( p.gene.symbol.equals( q.gene.symbol ) && near( p.x0, q.x0 ) && near( p.x1, q.x1 ) && ( p.dir == q.dir ),
                      "S06 flipped is S01: gene " + i );
        }
        // S03: B on the minus strand, the row itself not flipped
        final Row s03 = res.rows.get( index.get( "03" ) );
        ok &= ck( !s03.flip && ( s03.genes.get( 1 ).dir == -1 ) && ( s03.genes.get( 0 ).dir == 1 ), "S03 strands" );
        // S05: the inverted block E D C between B and F, pointing left
        final StringBuilder order = new StringBuilder();
        for( final PlacedGene g : res.rows.get( index.get( "05" ) ).genes ) {
            order.append( order.length() > 0 ? " " : "" ).append( g.gene.symbol ).append( g.dir > 0 ? ">" : "<" );
        }
        ok &= ck( order.toString().equals( "synA> synB> synE< synD< synC< synF> synG> synH> synI> synJ> synK>" ),
                  "S05 order: " + order );
        // S07: D deleted and no record -- padded by 2% of its own 10900 span
        final Row s07 = res.rows.get( index.get( "07" ) );
        ok &= ck( s07.anchored && !s07.cap_left && !s07.cap_right && near( s07.backbone_x0, -5117.5 )
                && near( s07.backbone_x1, 6217.5 ), "S07 row" );
        // S09: the record ends where the genes do: both caps, the backbone clamped to 1 .. 8700 around F's 2700.5
        final Row s09 = res.rows.get( index.get( "09" ) );
        ok &= ck( s09.cap_left && s09.cap_right && near( s09.backbone_x0, -2699.5 ) && near( s09.backbone_x1, 5999.5 ),
                  "S09 row" );
        // S11: the second E overlaps F and takes the second lane; G is back in the first
        final Row s11 = res.rows.get( index.get( "11" ) );
        final StringBuilder lanes = new StringBuilder();
        for( final PlacedGene g : s11.genes ) {
            lanes.append( lanes.length() > 0 ? " " : "" ).append( g.gene.symbol ).append( g.lane );
        }
        ok &= ck( ( s11.lanes == 2 ) && lanes.toString()
                .equals( "synA0 synB0 synC0 synD0 synE0 synF0 synE1 synG0 synH0 synI0 synJ0 synK0" ), "S11 lanes: " + lanes );
        // the extent: S08's backbone reaches furthest left, S12's furthest right
        ok &= ck( res.has_extent && near( res.min, -7361.5 ) && near( res.max, 7361.5 ), "extent " + res.min + " .. " + res.max );
        final Row s08 = res.rows.get( index.get( "08" ) ), s12 = res.rows.get( index.get( "12" ) );
        ok &= ck( near( s08.backbone_x0, -7361.5 ) && near( s08.backbone_x1, 6261.5 ), "S08 row" );
        ok &= ck( s12.anchored && near( s12.backbone_x0, -6261.5 ) && near( s12.backbone_x1, 7361.5 ), "S12 row" );
        // pixels: start 100, 0.01 px per bp, the extent's left edge -7361.5
        ok &= ck( near( GeneRegions.px( s01.backbone_x0, 100, 0.01, res.min ), 111.22, 1e-6 )
                && near( ( s01.backbone_x1 - s01.backbone_x0 ) * 0.01, 124.79, 1e-6 )
                && near( GeneRegions.px( a.x0, 100, 0.01, res.min ), 113.62, 1e-6 ) && near( ( a.x1 - a.x0 ) * 0.01, 9.99, 1e-6 ),
                  "S01 in pixels" );
        return ok;
    }

    private static boolean rowsUnanchored( final List<Region> regions, final Map<String, Integer> index ) {
        boolean ok = true;
        // Anchored on A: S12 has two and S09 none, so both are left-aligned at the anchored rows' left edge
        final TrackRows res = GeneRegions.geneTrackRows( regions, "fam:F001", "fam" );
        final Row s01 = res.rows.get( index.get( "01" ) );
        // A's midpoint 1500.5 at 0: the backbone 761 .. 13240 becomes -739.5 .. 11739.5
        ok &= ck( s01.anchored && near( s01.backbone_x0, -739.5 ) && near( s01.backbone_x1, 11739.5 ), "S01 on A" );
        final Row s12 = res.rows.get( index.get( "12" ) ), s09 = res.rows.get( index.get( "09" ) );
        ok &= ck( !s12.anchored && !s09.anchored && !s12.flip && !s09.flip, "S12 and S09 are not anchored on A" );
        // the left edge is the leftmost anchored backbone: S08's 739 - 1500.5 = -761.5; S06 flipped lands on -739.5
        ok &= ck( near( res.min, -761.5 ) && near( res.rows.get( index.get( "06" ) ).backbone_x0, -739.5 ), "extent left" );
        ok &= ck( near( s12.backbone_x0, -761.5 ) && near( s09.backbone_x0, -761.5 ), "left-aligned rows" );
        // S09 is 1..8700 with both caps: -761.5 .. 7937.5
        ok &= ck( near( s09.backbone_x1, 7937.5 ) && s09.cap_left && s09.cap_right, "S09 left-aligned" );
        // S12's first A at 1001 sits its pad (262) past the edge: -761.5 + 262 = -499.5
        ok &= ck( near( s12.genes.get( 0 ).x0, -499.5 ) && s12.genes.get( 0 ).gene.symbol.equals( "synA" )
                && s12.genes.get( 11 ).gene.symbol.equals( "synA" ), "S12 genes" );
        // no anchor at all: every backbone starts at 0
        final TrackRows none = GeneRegions.geneTrackRows( regions, null, "fam" );
        int rows = 0;
        boolean at_zero = true;
        for( final Row r : none.rows ) {
            if ( r != null ) {
                ++rows;
                at_zero &= near( r.backbone_x0, 0 ) && !r.anchored && !r.flip;
            }
        }
        ok &= ck( ( rows == 11 ) && at_zero, "no anchor: eleven rows, each from 0" );
        ok &= ck( near( none.min, 0 ) && near( none.max, 13623 ), "no-anchor extent " + none.min + " .. " + none.max );
        // an anchor the tree has not got behaves as none
        for( final Row r : GeneRegions.geneTrackRows( regions, "fam:F777", "fam" ).rows ) {
            ok &= ck( ( r == null ) || ( !r.anchored && near( r.backbone_x0, 0 ) ), "an unknown anchor is none" );
        }
        final List<Region> nothing = new ArrayList<>();
        nothing.add( null );
        nothing.add( null );
        final TrackRows empty = GeneRegions.geneTrackRows( nothing, "fam:F006", "fam" );
        ok &= ck( ( empty.rows.size() == 2 ) && ( empty.rows.get( 0 ) == null ) && !empty.has_extent, "nothing in, nothing out" );
        return ok;
    }

    // ---- families, the legend, the scale bar ------------------------------------------------------------------

    private static boolean summary( final List<Region> regions ) {
        boolean ok = true;
        final FamilySummary s = GeneRegions.geneFamilySummary( regions, "fam", null );
        // the eleven core families are shared; X's F099 is in one region only, Y has none
        ok &= ck( String.join( " ", s.names ).equals( "fam:F001 fam:F002 fam:F003 fam:F004 fam:F005 fam:F006 fam:F007 fam:F008 "
                + "fam:F009 fam:F010 fam:F011" ) && ( s.singletons == 1 ) && ( s.unfamilied == 1 ), "names: " + s.names );
        ok &= ck( ( s.legend.size() == 11 ) && ( s.legend.get( 4 ).genes == 12 ) && ( s.legend.get( 4 ).tips == 11 )
                && s.legend.get( 4 ).family.equals( "fam:F005" ) && ( s.legend.get( 5 ).genes == 11 )
                && ( s.legend.get( 3 ).tips == 10 ) && ( s.legend.get( 6 ).tips == 10 ), "legend rows" );
        // (the first row depends on the order the tips are listed in, which the two programs' readers do not share;
        //  by family, the numbers are the same)
        GeneRegions.FamilyRow first = null;
        for( final GeneRegions.FamilyRow row : s.legend ) {
            if ( row.family.equals( "fam:F001" ) ) {
                first = row;
            }
        }
        ok &= ck( ( first != null ) && ( first.tips == 10 ) && ( first.genes == 11 )
                && first.product.equals( "Replication initiation protein" ) && first.symbol.equals( "synA" ), "family A's row" );
        // with the tree's shared set given, a view of ONE region keeps its families coloured, while X stays a
        // singleton and a family not in the set is one too
        final List<Region> one = new ArrayList<>();
        for( final Region r : regions ) {
            if ( r != null ) {
                for( final Gene g : r.genes ) {
                    if ( g.symbol.equals( "intX" ) ) {
                        one.add( r );
                    }
                }
            }
        }
        final Set<String> shared = new HashSet<>( s.names );
        shared.remove( "fam:F011" );
        final FamilySummary view = GeneRegions.geneFamilySummary( one, "fam", shared );
        boolean all_once = true;
        for( final GeneRegions.FamilyRow row : view.legend ) {
            all_once &= row.tips == 1;
        }
        ok &= ck( ( one.size() == 1 ) && ( view.names.size() == 10 ) && ( view.legend.size() == 10 ) && ( view.singletons == 2 )
                && ( view.unfamilied == 1 ) && all_once, "a view with the tree's shared set" );
        // plf: A and B share P001
        final FamilySummary pl = GeneRegions.geneFamilySummary( regions, "plf", null );
        GeneRegions.FamilyRow p001 = null;
        for( final GeneRegions.FamilyRow row : pl.legend ) {
            if ( row.family.equals( "plf:P001" ) ) {
                p001 = row;
            }
        }
        ok &= ck( ( pl.names.size() == 10 ) && ( p001 != null ) && ( p001.genes == 21 ) && ( pl.unfamilied == 2 ), "plf summary" );
        return ok;
    }

    private static boolean scaleBar() {
        boolean ok = true;
        final Object[] bar = GeneRegions.geneScaleBar( 0.01, 80 );
        ok &= ck( ( bar != null ) && ( (Double) bar[ 0 ] == 10000 ) && near( (Double) bar[ 1 ], 100 ) && bar[ 2 ].equals( "10 kb" ),
                  "10 kb bar" );
        final Object[] small = GeneRegions.geneScaleBar( 0.5, 80 );
        ok &= ck( ( small != null ) && ( (Double) small[ 0 ] == 200 ) && near( (Double) small[ 1 ], 100 )
                && small[ 2 ].equals( "200 bp" ), "200 bp bar" );
        ok &= ck( GeneRegions.geneScaleBar( 0.0015, 80 )[ 2 ].equals( "50 kb" ) && ( GeneRegions.geneScaleBar( 0, 80 ) == null ),
                  "bars" );
        return ok;
    }

    /** A tip whose sequences are genes written "location family". */
    private static PhylogenyNode genome( final String... genes ) {
        final PhylogenyNode n = new PhylogenyNode();
        for( final String g : genes ) {
            final org.forester.phylogeny.data.Sequence s = new org.forester.phylogeny.data.Sequence();
            s.setLocation( g.substring( 0, g.indexOf( ' ' ) ) );
            s.addAnnotation( new org.forester.phylogeny.data.Annotation( g.substring( g.indexOf( ' ' ) + 1 ) ) );
            n.getNodeData().addSequence( s );
        }
        return n;
    }

    private static boolean near( final double a, final double b ) {
        return near( a, b, 1e-9 );
    }

    private static boolean near( final double a, final double b, final double eps ) {
        return Math.abs( a - b ) <= eps;
    }

    private static boolean ck( final boolean condition, final String what ) {
        if ( !condition ) {
            System.out.println( "  [GeneRegionsTest] " + what );
        }
        return condition;
    }
}
