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

package org.forester.archaeopteryx;

import java.awt.GraphicsEnvironment;
import java.io.File;
import java.util.List;

import javax.swing.JFrame;
import javax.swing.SwingUtilities;

import org.forester.archaeopteryx.tools.NodeDataImporter;
import org.forester.io.parsers.phyloxml.PhyloXmlParser;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;

/**
 * Integration test for the "Import Metadata (CSV/TSV)" tool: dogfoods the import-annotations demo (a plain-named
 * tip tree + its companion CSV) on a real {@link MainFrame}/{@link TreePanel}, drives the UI-free apply+refresh, and
 * asserts the keyed join wrote the columns onto the tips, surfaced them in "Color by", and appended a provenance
 * sentence -- plus a negative control (matching by taxonomy, which these plain tips lack, annotates nothing).
 * Headful; a green no-op when headless.
 */
public final class ImportAnnotationsToolTest {

    public static void main( final String[] args ) {
        final boolean ok = test();
        System.out.println( "ImportAnnotationsTool: " + ( ok ? "OK." : "FAILED." ) );
        System.exit( ok ? 0 : 1 );
    }

    public static boolean test() {
        if ( !buildColumnPlanOk() || !provenanceOk() || !readUrlToStringOk() || !addressRefusedOk() ) {
            return false; // pure, headless-safe checks
        }
        if ( GraphicsEnvironment.isHeadless() ) {
            return true;
        }
        if ( !loadHookRestoresProfileOk() ) {
            return false;
        }
        try {
            final File dir = new File( System.getProperty( "user.dir" ), "forester/demo" );
            final File tree_file = new File( dir, "import-annotations.xml" );
            final File csv_file = new File( dir, "import-annotations.csv" );
            if ( !tree_file.exists() || !csv_file.exists() ) {
                return fail( "demo files missing under " + dir.getAbsolutePath() );
            }
            final Phylogeny phy = ParserBasedPhylogenyFactory.getInstance()
                    .create( tree_file, PhyloXmlParser.createPhyloXmlParser() )[ 0 ];
            final String csv = java.nio.file.Files.readString( csv_file.toPath() );
            final Configuration conf = new Configuration();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait(
                    () -> mf[ 0 ] = MainFrameApplication.createInstance( new Phylogeny[] { phy }, conf, "import" ) );
            final boolean[] ok = { true };
            SwingUtilities.invokeAndWait( () -> {
                final MainFrame frame = mf[ 0 ];
                try {
                    final TreePanel tp = frame.getMainPanel().getCurrentTreePanel();
                    final Phylogeny live = tp.getPhylogeny();
                    final NodeDataImporter.Table table = NodeDataImporter.parseTable( csv );
                    final int key_col = table.defaultKeyColumn();
                    // NEGATIVE control: matching by taxonomy (which these plain-named tips lack) annotates nothing
                    final NodeDataImporter.ImportResult none = frame.importAnnotationsAndRefit( live, table, key_col,
                            NodeDataImporter.MatchBy.TAXONOMY_ID, NodeDataImporter.ColumnPlan.importAll( table ),
                            "import-annotations.csv" );
                    if ( none.getTipsAnnotated() != 0 ) {
                        fail( ok, "a taxonomy match on plain-named tips should annotate nothing, got "
                                + none.getTipsAnnotated() );
                    }
                    if ( tip( live, "isolate_01" ).getNodeData().getProperties() != null ) {
                        fail( ok, "the failed (taxonomy) match must not have written any property" );
                    }
                    // POSITIVE: match by tip name, with a ColumnPlan that RENAMES the "reads" column -> meta:depth
                    // (headers: name,host,country,reads -> column 3), exercising the plan through the refit
                    final NodeDataImporter.ColumnPlan plan = NodeDataImporter.ColumnPlan.importAll( table );
                    plan.setHeader( 3, "depth" );
                    final NodeDataImporter.ImportResult res = frame.importAnnotationsAndRefit( live, table, key_col,
                            NodeDataImporter.MatchBy.TIP_NAME, plan, "import-annotations.csv" );
                    if ( res.getTipsAnnotated() != 12 ) {
                        fail( ok, "a tip-name join should annotate all 12 tips, got " + res.getTipsAnnotated() );
                    }
                    final PhylogenyNode t1 = tip( live, "isolate_01" );
                    if ( !"mosquito".equals( propertyValue( t1, "meta:host" ) )
                            || !"1200".equals( propertyValue( t1, "meta:depth" ) )
                            || ( propertyValue( t1, "meta:reads" ) != null ) ) {
                        fail( ok, "isolate_01 should carry data:host=mosquito and the RENAMED data:depth=1200 (not data:reads)" );
                    }
                    // the binary 'resistant' column (last col) imported too, and a BLANK cell is left ABSENT
                    // (never-clobber) -- which is exactly what makes it render as a "nothing" Symbol mark
                    if ( !"yes".equals( propertyValue( t1, "meta:resistant" ) ) ) {
                        fail( ok, "isolate_01 should carry the imported data:resistant=yes" );
                    }
                    if ( propertyValue( tip( live, "isolate_04" ), "meta:resistant" ) != null ) {
                        fail( ok, "isolate_04's blank 'resistant' cell must import NO data:resistant property" );
                    }
                    // the quoted CSV field with an embedded comma survived the parse + join
                    if ( !"Congo, DR".equals( propertyValue( tip( live, "isolate_07" ), "meta:country" ) ) ) {
                        fail( ok, "the quoted country with an embedded comma should import intact: "
                                + propertyValue( tip( live, "isolate_07" ), "meta:country" ) );
                    }
                    // the imported columns are now offered in the "Color by" dropdown (immediately usable)
                    final List<String> refs = tp.getControlPanel().colorByPropertyRefs();
                    if ( !refs.contains( "meta:host" ) || !refs.contains( "meta:depth" ) ) {
                        fail( ok, "the Color-by dropdown should now offer the imported columns: " + refs );
                    }
                    // a provenance sentence was appended to the tree description
                    final String desc = live.getDescription();
                    if ( ( desc == null ) || !desc.contains( "Imported metadata from table" ) ) {
                        fail( ok, "an import should append a provenance sentence: " + desc );
                    }
                    // RE-IMPORT: a stored profile (source path + key/match + column mapping) re-applies with one click.
                    // Rename reads -> a DISTINCT ref (coverage) so the re-import's own rename is isolated (the earlier
                    // import wrote data:depth, so re-using "depth" would be masked by never-clobber).
                    final NodeDataImporter.ColumnPlan prof_plan = NodeDataImporter.ColumnPlan.importAll( table );
                    prof_plan.setHeader( 3, "coverage" ); // reads (col 3) -> data:coverage
                    tp.setLastImportProfile( NodeDataImporter.ImportProfile.from( table, key_col,
                            NodeDataImporter.MatchBy.TIP_NAME, prof_plan, csv_file.getAbsolutePath(), false ) );
                    if ( tp.getLastImportProfile() == null ) {
                        fail( ok, "the import profile should be stored on the tree for Re-import" );
                    }
                    try {
                        final NodeDataImporter.ImportResult re = frame.reimportAnnotationsAndRefit( live,
                                tp.getLastImportProfile() );
                        if ( re.getTipsAnnotated() != 12 ) {
                            fail( ok, "Re-import should re-annotate all 12 tips, got " + re.getTipsAnnotated() );
                        }
                        if ( !"1200".equals( propertyValue( tip( live, "isolate_01" ), "meta:coverage" ) ) ) {
                            fail( ok, "Re-import should re-read the file and honor the profile's rename (reads->meta:coverage)" );
                        }
                    }
                    catch ( final java.io.IOException e ) {
                        fail( ok, "Re-import could not re-read the source: " + e );
                    }
                    // RE-IMPORT FROM AN ADDRESS: a remembered address with credentials (a tree saved by an older
                    // version, or by somebody else) is refused with nothing sent; the same one without them works
                    final int[] hits = { 0 };
                    com.sun.net.httpserver.HttpServer server = null;
                    try {
                        server = tableServer( java.nio.file.Files.readString( csv_file.toPath() ), hits );
                        final String host = "127.0.0.1:" + server.getAddress().getPort() + "/t.csv";
                        final NodeDataImporter.ImportResult from_address = frame.reimportAnnotationsAndRefit( live,
                                NodeDataImporter.ImportProfile.from( table, key_col,
                                        NodeDataImporter.MatchBy.TIP_NAME, prof_plan, "http://" + host, true ) );
                        if ( ( from_address.getTipsAnnotated() != 12 ) || ( hits[ 0 ] != 1 ) ) {
                            fail( ok, "control: Re-import from an address should annotate 12 tips with one request, got "
                                    + from_address.getTipsAnnotated() + " and " + hits[ 0 ] );
                        }
                        try {
                            frame.reimportAnnotationsAndRefit( live, NodeDataImporter.ImportProfile.from( table,
                                    key_col, NodeDataImporter.MatchBy.TIP_NAME, prof_plan,
                                    "http://user:s3cr3t@" + host, true ) );
                            fail( ok, "Re-import from an address with credentials should be refused" );
                        }
                        catch ( final java.io.IOException e ) {
                            if ( !NodeDataImporter.CREDENTIALS_IN_ADDRESS.equals( e.getMessage() ) ) {
                                fail( ok, "Re-import refused for the wrong reason: " + e.getMessage() );
                            }
                        }
                        if ( hits[ 0 ] != 1 ) {
                            fail( ok, "a refused Re-import must send nothing" );
                        }
                    }
                    catch ( final java.io.IOException e ) {
                        fail( ok, "Re-import from an address: " + e );
                    }
                    finally {
                        if ( server != null ) {
                            server.stop( 0 );
                        }
                    }
                }
                catch ( final Throwable t ) {
                    fail( ok, "unexpected: " + t );
                }
                finally {
                    frame.dispose();
                }
            } );
            return ok[ 0 ];
        }
        catch ( final Throwable e ) {
            e.printStackTrace();
            return false;
        }
    }

    /** LOAD HOOK: opening a tree that CARRIES a persisted import profile (written on the root by a prior import)
     *  restores the session's one-click Re-import state -- MainPanel.addPhylogenyInNewTab reads it back on every new
     *  tab. Drives the real createInstance load path and asserts getLastImportProfile() comes back intact. Headful. */
    private static boolean loadHookRestoresProfileOk() {
        try {
            final Phylogeny carrier = new Phylogeny();
            final PhylogenyNode root = new PhylogenyNode();
            final PhylogenyNode a = new PhylogenyNode();
            a.setName( "A" );
            final PhylogenyNode b = new PhylogenyNode();
            b.setName( "B" );
            root.addAsChild( a );
            root.addAsChild( b );
            carrier.setRoot( root );
            carrier.setRooted( true );
            carrier.externalNodesHaveChanged();
            final NodeDataImporter.Table table = NodeDataImporter.parseTable( "name,host\nA,cat\nB,dog\n" );
            final NodeDataImporter.ImportProfile profile = NodeDataImporter.ImportProfile.from( table, 0,
                    NodeDataImporter.MatchBy.TIP_NAME, NodeDataImporter.ColumnPlan.importAll( table ),
                    "/data/hosts.csv", false );
            NodeDataImporter.writeProfileToTree( carrier, profile ); // persist it on the root, as a real import would
            final Configuration conf = new Configuration();
            final MainFrame[] mf = new MainFrame[ 1 ];
            SwingUtilities.invokeAndWait( () -> mf[ 0 ] = MainFrameApplication
                    .createInstance( new Phylogeny[] { carrier }, conf, "carrier" ) );
            final boolean[] ok = { true };
            SwingUtilities.invokeAndWait( () -> {
                try {
                    final NodeDataImporter.ImportProfile restored = mf[ 0 ].getMainPanel().getCurrentTreePanel()
                            .getLastImportProfile();
                    if ( restored == null ) {
                        fail( ok, "opening a profile-carrying tree should restore the Re-import profile on the tab" );
                    }
                    else if ( !profile.serialize().equals( restored.serialize() ) ) {
                        fail( ok, "the restored profile should equal the persisted one: " + restored.serialize() );
                    }
                }
                finally {
                    mf[ 0 ].dispose();
                }
            } );
            return ok[ 0 ];
        }
        catch ( final Throwable t ) {
            return fail( "loadHookRestoresProfileOk: " + t );
        }
    }

    /** Pure: MainFrame.buildColumnPlan excludes the key + unchecked columns and applies renames (the one source of
     *  truth the dialog's preview and commit both use). */
    private static boolean buildColumnPlanOk() {
        final NodeDataImporter.Table t = NodeDataImporter.parseTable( "name,host,reads\nA,cat,5\n" );
        final NodeDataImporter.ColumnPlan plan = MainFrame.buildColumnPlan( t, 0, new boolean[] { true, true, false },
                new String[] { "name", "animal", "reads" } );
        if ( plan.isIncluded( 0 ) ) {
            return fail( "buildColumnPlan must exclude the key column" );
        }
        if ( !plan.isIncluded( 1 ) || !"animal".equals( plan.header( 1 ) ) ) {
            return fail( "buildColumnPlan must include + rename a checked column" );
        }
        if ( plan.isIncluded( 2 ) ) {
            return fail( "buildColumnPlan must exclude an unchecked column" );
        }
        return true;
    }

    /** Pure: MainFrame.importProvenance formats the append sentence (plural/singular, source, match-by, columns). */
    private static boolean provenanceOk() {
        final String p = MainFrame.importProvenance( java.util.List.of( "meta:host", "meta:reads" ), 3, 5, "t.csv",
                NodeDataImporter.MatchBy.TIP_NAME );
        if ( !p.contains( "\"t.csv\"" ) || !p.contains( "onto 3 of 5 tips" ) || !p.contains( "matched by tip name" )
                || !p.contains( "Columns: meta:host, meta:reads" ) ) {
            return fail( "importProvenance format wrong: " + p );
        }
        final String p1 = MainFrame.importProvenance( java.util.List.of(), 1, 1, "x",
                NodeDataImporter.MatchBy.SEQUENCE_ACCESSION );
        if ( !p1.contains( "onto 1 of 1 tip " ) || p1.contains( "Columns:" ) ) {
            return fail( "importProvenance singular / no-columns case wrong: " + p1 );
        }
        return true;
    }

    /** Pure: ForesterUtil.readUrlToString reads a whole body (via a file: URL) preserving newlines inside a quoted
     *  CSV field -- the raw URL fetch that the line-based readUrl loses. */
    private static boolean readUrlToStringOk() {
        try {
            final File tmp = File.createTempFile( "aptx_import_probe", ".csv" );
            tmp.deleteOnExit();
            // an embedded-newline quoted field AND a non-ASCII value (readUrlToString reads exact UTF-8)
            java.nio.file.Files.write( tmp.toPath(),
                    "name,note,city\nA,\"line1\nline2\",Zürich\n".getBytes( java.nio.charset.StandardCharsets.UTF_8 ) );
            final String body = org.forester.util.ForesterUtil.readUrlToString( tmp.toURI().toString() );
            if ( !body.contains( "line1\nline2" ) || !body.contains( "Zürich" ) ) {
                return fail( "readUrlToString should preserve an embedded newline + a UTF-8 value: " + body );
            }
            final NodeDataImporter.Table t = NodeDataImporter.parseTable( body );
            if ( ( t.getRowCount() != 1 ) || !"line1\nline2".equals( t.getCell( 0, 1 ) )
                    || !"Zürich".equals( t.getCell( 0, 2 ) ) ) {
                return fail( "a fetched multi-line quoted field + UTF-8 value should parse as one row" );
            }
            return true;
        }
        catch ( final Exception e ) {
            return fail( "readUrlToString: " + e );
        }
    }

    /** A local web server handing out one table and counting the requests it gets. */
    private static com.sun.net.httpserver.HttpServer tableServer( final String table, final int[] hits )
            throws java.io.IOException {
        final com.sun.net.httpserver.HttpServer server = com.sun.net.httpserver.HttpServer
                .create( new java.net.InetSocketAddress( java.net.InetAddress.getLoopbackAddress(), 0 ), 0 );
        server.createContext( "/", exchange -> {
            synchronized ( hits ) {
                ++hits[ 0 ];
            }
            final byte[] body = table.getBytes( java.nio.charset.StandardCharsets.UTF_8 );
            exchange.sendResponseHeaders( 200, body.length );
            exchange.getResponseBody().write( body );
            exchange.close();
        } );
        server.start();
        return server;
    }

    /** Import Metadata from URL: an address with a user name or password is refused BEFORE anything is sent, and
     *  the refusal does not repeat the address; the same address without them is fetched. */
    private static boolean addressRefusedOk() {
        final int[] hits = { 0 };
        com.sun.net.httpserver.HttpServer server = null;
        try {
            server = tableServer( "name,host\nA,cat\n", hits );
            final String host = "127.0.0.1:" + server.getAddress().getPort() + "/t.csv";
            final String body = MainFrame.readImportAddress( "http://" + host );
            if ( !body.contains( "A,cat" ) || ( hits[ 0 ] != 1 ) ) {
                return fail( "control: an address without credentials should be fetched (requests " + hits[ 0 ]
                        + "): " + body );
            }
            for( final String creds : new String[] { "user:s3cr3t@", "user@", ":s3cr3t@" } ) {
                try {
                    MainFrame.readImportAddress( "http://" + creds + host );
                    return fail( "an address with \"" + creds + "\" should be refused" );
                }
                catch ( final java.io.IOException e ) {
                    if ( !NodeDataImporter.CREDENTIALS_IN_ADDRESS.equals( e.getMessage() ) ) {
                        return fail( "refused for the wrong reason, or the address repeated: " + e.getMessage() );
                    }
                    final String told = MainFrame.importFailureText( "Failed to fetch ", "http://" + creds + host, e );
                    if ( told.contains( "s3cr3t" ) || told.contains( "127.0.0.1" )
                            || !told.contains( "user name or password" ) ) {
                        return fail( "the user must be told the reason without the address: " + told );
                    }
                }
            }
            if ( hits[ 0 ] != 1 ) {
                return fail( "a refused address must send nothing: the server got " + ( hits[ 0 ] - 1 ) + " more" );
            }
            // any other failure still names its source
            final String other = MainFrame.importFailureText( "Failed to fetch ", "http://" + host,
                    new java.io.IOException( "timed out" ) );
            if ( !other.equals( "Failed to fetch http://" + host + ":\ntimed out" ) ) {
                return fail( "another failure should name the source and the reason: " + other );
            }
            return true;
        }
        catch ( final Exception e ) {
            return fail( "addressRefused: " + e );
        }
        finally {
            if ( server != null ) {
                server.stop( 0 );
            }
        }
    }

    private static PhylogenyNode tip( final Phylogeny phy, final String name ) {
        for( final PhylogenyNode n : phy.getExternalNodes() ) {
            if ( name.equals( n.getName() ) ) {
                return n;
            }
        }
        throw new IllegalStateException( "no tip named " + name );
    }

    private static String propertyValue( final PhylogenyNode n, final String ref ) {
        if ( n.getNodeData().getProperties() == null ) {
            return null;
        }
        final List<Property> ps = n.getNodeData().getProperties().getPropertiesWithGivenRef( ref );
        return ( ( ps != null ) && !ps.isEmpty() ) ? ps.get( 0 ).getValue() : null;
    }

    private static boolean fail( final String msg ) {
        System.out.println( "  [ImportAnnotationsToolTest] " + msg );
        return false;
    }

    private static void fail( final boolean[] ok, final String msg ) {
        System.out.println( "  [ImportAnnotationsToolTest] " + msg );
        ok[ 0 ] = false;
    }

    private ImportAnnotationsToolTest() {
    }
}
