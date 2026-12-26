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

package org.forester.test;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.StringWriter;
import java.io.Writer;
import java.util.ArrayList;
import java.util.Date;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.SortedSet;

import org.forester.application.support_transfer;
import org.forester.archaeopteryx.TreePanelUtil;
import org.forester.development.DevelopmentTools;
import org.forester.evoinference.TestPhylogenyReconstruction;
import org.forester.evoinference.matrix.character.BasicCharacterStateMatrix;
import org.forester.evoinference.matrix.character.CharacterStateMatrix;
import org.forester.evoinference.matrix.character.CharacterStateMatrix.BinaryStates;
import org.forester.go.TestGo;
import org.forester.io.parsers.FastaParser;
import org.forester.io.parsers.GeneralMsaParser;
import org.forester.io.parsers.HmmscanPerDomainTableParser;
import org.forester.io.parsers.HmmscanPerDomainTableParser.INDIVIDUAL_SCORE_CUTOFF;
import org.forester.io.parsers.nexus.NexusBinaryStatesMatrixParser;
import org.forester.io.parsers.nexus.NexusCharactersParser;
import org.forester.io.parsers.nexus.NexusPhylogeniesParser;
import org.forester.io.parsers.nhx.NHXParser;
import org.forester.io.parsers.nhx.NHXParser.TAXONOMY_EXTRACTION;
import org.forester.io.parsers.phyloxml.PhyloXmlParser;
import org.forester.io.parsers.tol.TolParser;
import org.forester.io.parsers.util.ParserUtils;
import org.forester.io.parsers.nexus.NexusConstants;
import org.forester.io.writers.PhylogenyWriter;
import org.forester.io.writers.SequenceWriter;
import org.forester.msa.BasicMsa;
import org.forester.msa.DeleteableMsa;
import org.forester.msa.Mafft;
import org.forester.msa.Msa;
import org.forester.msa.Msa.MSA_FORMAT;
import org.forester.msa.MsaInferrer;
import org.forester.msa.MsaMethods;
import org.forester.pccx.TestPccx;
import org.forester.phylogeny.Phylogeny;
import org.forester.phylogeny.PhylogenyBranch;
import org.forester.phylogeny.PhylogenyMethods;
import org.forester.phylogeny.PhylogenyNode;
import org.forester.phylogeny.PhylogenyNode.NH_CONVERSION_SUPPORT_VALUE_STYLE;
import org.forester.phylogeny.data.Accession;
import org.forester.phylogeny.data.BinaryCharacters;
import org.forester.phylogeny.data.BranchWidth;
import org.forester.phylogeny.data.Confidence;
import org.forester.phylogeny.data.Distribution;
import org.forester.phylogeny.data.DomainArchitecture;
import org.forester.phylogeny.data.Event;
import org.forester.phylogeny.data.Identifier;
import org.forester.phylogeny.data.PhylogenyData;
import org.forester.phylogeny.data.PhylogenyDataUtil;
import org.forester.phylogeny.data.Polygon;
import org.forester.phylogeny.data.PropertiesList;
import org.forester.phylogeny.data.Property;
import org.forester.phylogeny.data.Property.AppliesTo;
import org.forester.phylogeny.data.ProteinDomain;
import org.forester.phylogeny.data.Taxonomy;
import org.forester.phylogeny.factories.ParserBasedPhylogenyFactory;
import org.forester.phylogeny.factories.PhylogenyFactory;
import org.forester.phylogeny.iterators.PhylogenyNodeIterator;
import org.forester.protein.BasicDomain;
import org.forester.protein.BasicProtein;
import org.forester.protein.Domain;
import org.forester.protein.Protein;
import org.forester.protein.ProteinId;
import org.forester.rio.TestRIO;
import org.forester.sdi.SDI;
import org.forester.sdi.SDIR;
import org.forester.sdi.TestGSDI;
import org.forester.sequence.BasicSequence;
import org.forester.sequence.MolecularSequence;
import org.forester.species.BasicSpecies;
import org.forester.species.Species;
import org.forester.surfacing.TestSurfacing;
import org.forester.tools.ConfidenceAssessor;
import org.forester.tools.SupportCount;
import org.forester.tools.TreeSplitMatrix;
import org.forester.util.AsciiHistogram;
import org.forester.util.BasicDescriptiveStatistics;
import org.forester.util.BasicTable;
import org.forester.util.BasicTableParser;
import org.forester.util.DescriptiveStatistics;
import org.forester.util.ForesterConstants;
import org.forester.util.ForesterUtil;
import org.forester.util.GeneralTable;
import org.forester.util.SequenceAccessionTools;

@SuppressWarnings("unused")
public final class Test {

    private final static String PATH_TO_RESOURCES = System.getProperty("user.dir")
            + ForesterUtil.getFileSeparator() + "forester/resources" + ForesterUtil.getFileSeparator();
    private final static String PATH_TO_TEST_DATA = System.getProperty("user.dir")
            + ForesterUtil.getFileSeparator() + "forester/test_data" + ForesterUtil.getFileSeparator();

    private static final String PHYLOXML_LOCAL_XSD = PATH_TO_RESOURCES + "phyloxml_schema/"
            + ForesterConstants.PHYLO_XML_VERSION + "/" + ForesterConstants.PHYLO_XML_XSD;
    private static final String PHYLOXML_REMOTE_XSD = ForesterConstants.PHYLO_XML_LOCATION + "/"
            + ForesterConstants.PHYLO_XML_VERSION + "/" + ForesterConstants.PHYLO_XML_XSD;
    private final static boolean USE_LOCAL_PHYLOXML_SCHEMA = true;
    private final static double ZERO_DIFF = 1.0E-9;

    private static boolean isEqual(final double a, final double b) {
        return ((Math.abs(a - b)) < Test.ZERO_DIFF);
    }

    public static void main(final String[] args) {
        System.out.println("[Java version: " + ForesterUtil.JAVA_VERSION + " " + ForesterUtil.JAVA_VENDOR + "]");
        System.out.println("[OS: " + ForesterUtil.OS_NAME + " " + ForesterUtil.OS_ARCH + " " + ForesterUtil.OS_VERSION
                + "]");
        Locale.setDefault(Locale.US);
        System.out.println("[Locale: " + Locale.getDefault() + "]");
        // Initialise java.awt.event.MouseEvent HERE, before any window exists. Its static initialiser asks the
        // toolkit for the number of mouse buttons, which takes the AWT lock; on X11 the toolkit thread, holding that
        // lock, needs the same class to deliver the pointer-enters-window event of a new window. When a test's first
        // synthetic MouseEvent (built on the event thread) and that real event meet, the two threads wait on each
        // other for ever: the suite's first window, AnnotationColumnDragTest, hung that way on Linux (CI runs
        // 47037849304 and 47449423680; the second one's thread dumps show both sides). With no window there is no
        // such event, so initialising it now cannot deadlock. The program itself never builds a MouseEvent first.
        try {
            Class.forName("java.awt.event.MouseEvent");
        }
        catch (final Throwable ignored) {
            // nothing to prepare then (a headless run)
        }
        // Isolate persisted app state (the taxonomy cache AND the GUI display-settings file, both under
        // ~/.archaeopteryx) from the developer's real home directory: point the shared override property at a
        // throwaway temp dir. Otherwise the headful GUI tests that construct MainFrameApplication would read the
        // real display-settings.properties and inherit whatever toggles the developer last saved -- making
        // pixel/geometry-sensitive tests depend on machine state. Only set it if the harness hasn't already.
        if (System.getProperty("archaeopteryx.cache.dir") == null) {
            try {
                final java.nio.file.Path tmp = java.nio.file.Files.createTempDirectory("aptx-test-cache");
                System.setProperty("archaeopteryx.cache.dir", tmp.toString());
                // deleteOnExit() removes only an EMPTY directory, and the tests leave files here (the saved theme at
                // least): remove the contents, deepest first, then the folder, as the JVM ends
                Runtime.getRuntime().addShutdownHook(new Thread(() -> {
                    try (java.util.stream.Stream<java.nio.file.Path> paths = java.nio.file.Files.walk(tmp)) {
                        paths.sorted(java.util.Comparator.reverseOrder()).forEach(q -> q.toFile().delete());
                    } catch (final Exception e) {
                        // best-effort: a leftover temp folder is harmless
                    }
                }));
            } catch (final Exception e) {
                // best-effort: fall back to the real dir (tests still run, just not isolated)
            }
        }
        int failed = 0;
        int succeeded = 0;
        System.out.print("[Test if directory with files for testing exists/is readable: ");
        if (Test.testDir(PATH_TO_TEST_DATA)) {
            System.out.println("OK.]");
        } else {
            System.out.println("could not find/read from directory \"" + PATH_TO_TEST_DATA + "\".]");
            System.out.println("Testing aborted.");
            System.exit(-1);
        }
        System.out.print("[Test if resources directory exists/is readable: ");
        if (testDir(PATH_TO_RESOURCES)) {
            System.out.println("OK.]");
        } else {
            System.out.println("could not find/read from directory \"" + Test.PATH_TO_RESOURCES + "\".]");
            System.out.println("Testing aborted.");
            System.exit(-1);
        }
        final long start_time = new Date().getTime();
        System.out.print("Basic node methods: ");
        if (Test.testBasicNodeMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Property color scheme: ");
        if (org.forester.archaeopteryx.PropertyColorSchemeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Annotation columns: ");
        if (org.forester.archaeopteryx.AnnotationColumnsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Matrix column order: ");
        if (org.forester.archaeopteryx.MatrixColumnOrderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Annotation column drag: ");
        if (org.forester.archaeopteryx.AnnotationColumnDragTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Matrix column order menu: ");
        if (org.forester.archaeopteryx.MatrixColumnOrderMenuTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Pangenome joint contract: ");
        if (org.forester.archaeopteryx.PangenomeContractTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Properties list order: ");
        if (org.forester.phylogeny.data.PropertiesListTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Label properties: ");
        if (org.forester.archaeopteryx.LabelPropertiesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Annotation columns tool: ");
        if (org.forester.archaeopteryx.AnnotationColumnsToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tip images: ");
        if (org.forester.archaeopteryx.TipImageTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tip images render: ");
        if (org.forester.archaeopteryx.TipImageRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node data draft: ");
        if (org.forester.archaeopteryx.NodeDataDraftTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node data form: ");
        if (org.forester.archaeopteryx.NodeDataFormTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node data links: ");
        if (org.forester.archaeopteryx.NodeDataLinksTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node click/hover target (floor, nearest wins): ");
        if (org.forester.archaeopteryx.NodeHitTargetTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Font bounds (legend 11-16 pt, tree font 2-32 pt on every way in): ");
        if (org.forester.archaeopteryx.FontBoundsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rank dialogs (each row its own height, fits a laptop screen): ");
        if (org.forester.archaeopteryx.RankDialogLayoutTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Shaded clade boxes (two legends, names, unrooted): ");
        if (org.forester.archaeopteryx.CladeBoxesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade names (size, room, the mark's hover card): ");
        if (org.forester.archaeopteryx.CladeNameSizeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rank palette (own colours, shared names, a figure's Color by off): ");
        if (org.forester.archaeopteryx.RankPaletteTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial labels as measured: ");
        if (org.forester.archaeopteryx.RadialShortenLabelsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node frame: ");
        if (org.forester.archaeopteryx.NodeFrameTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node hover card: ");
        if (org.forester.archaeopteryx.NodeHoverCardTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node window rebind: ");
        if (org.forester.archaeopteryx.NodeWindowRebindTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Edit followers (clade bands, columns, node windows follow a data edit): ");
        if (org.forester.archaeopteryx.EditFollowersTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Visualization lifecycle (view never reclassifies, edit keeps the choice): ");
        if (org.forester.archaeopteryx.VisualizationLifecycleTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain palette (no name-hash colours; a second window keeps them): ");
        if (org.forester.archaeopteryx.DomainPaletteTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain placement (residue r covers [(r-1)f, rf]): ");
        if (org.forester.archaeopteryx.phylogeny.data.RenderableDomainArchitectureTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain legend order (follows the display, incl. Reverse Tip Order): ");
        if (org.forester.archaeopteryx.DomainLegendOrderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain track width in radial layouts (d+/d- step the radial width): ");
        if (org.forester.archaeopteryx.DomainRadialWidthTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node hover card: ");
        if (org.forester.archaeopteryx.NodeHoverCardTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree properties draft: ");
        if (org.forester.archaeopteryx.TreePropertiesDraftTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree facts: ");
        if (org.forester.archaeopteryx.TreeFactsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree text: ");
        if (org.forester.archaeopteryx.TreeTextTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Form widgets: ");
        if (org.forester.archaeopteryx.FormWidgetsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree properties form: ");
        if (org.forester.archaeopteryx.TreePropertiesFormTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree windows: ");
        if (org.forester.archaeopteryx.TreeWindowsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Update check: ");
        if (org.forester.archaeopteryx.UpdateCheckTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node menu (a click opens it, nothing sticky): ");
        if (org.forester.archaeopteryx.NodeMenuTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("One GUI font (menus, control panel, node menu; the theme switch keeps it): ");
        if (org.forester.archaeopteryx.GuiFontTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Settings dialog stacking (its dialogs are owned by it; one Settings dialog at a time): ");
        if (org.forester.archaeopteryx.SettingsDialogStackingTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Launch theme (the whole window wears the theme asked for; menu-bar hover legible): ");
        if (org.forester.archaeopteryx.LaunchThemeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Recent files (Open Recent history): ");
        if (org.forester.archaeopteryx.RecentFilesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Chrome colors (chrome must not wear data colors): ");
        if (org.forester.archaeopteryx.ChromeColorsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node popup lifecycle (rollover popup never stranded): ");
        if (org.forester.archaeopteryx.NodePopupLifecycleTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA conservation measures: ");
        if (org.forester.archaeopteryx.MsaConservationTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Figure spec (save/restore a figure): ");
        if (org.forester.archaeopteryx.FigureSpecTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Saved figure wins over the load-time guesses: ");
        if (org.forester.archaeopteryx.SavedFigureWinsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Metadata wording (one word, everything users see): ");
        if (org.forester.archaeopteryx.MetadataWordingTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Heat-map cell borders: ");
        if (org.forester.archaeopteryx.HeatmapCellBorderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Per-tab display state: ");
        if (org.forester.archaeopteryx.PerTabDisplayStateTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy id provider (UniProt/NCBI) reconciliation: ");
        if (org.forester.archaeopteryx.TaxonomyIdProviderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Error log: ");
        if (org.forester.archaeopteryx.ErrorLogTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade bands after node deletion: ");
        if (org.forester.archaeopteryx.CladeBandStaleNodeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA hit test: ");
        if (org.forester.archaeopteryx.MsaHitTestTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Residue info (MSA readout): ");
        if (org.forester.archaeopteryx.ResidueInfoTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA colors: ");
        if (org.forester.archaeopteryx.MsaColorsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Alignment importer: ");
        if (org.forester.archaeopteryx.AlignmentImporterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA track render: ");
        if (org.forester.archaeopteryx.MsaTrackRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Control panel cheat sheet: ");
        if (org.forester.archaeopteryx.ControlPanelCheatSheetTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA sequence logo: ");
        if (org.forester.archaeopteryx.MsaLogoTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial tip labels: ");
        if (org.forester.archaeopteryx.RadialTipLabelRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Oriented occupancy: ");
        if (org.forester.archaeopteryx.OrientedOccupancyTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Branch obstacles: ");
        if (org.forester.archaeopteryx.BranchObstaclesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Circular first paint: ");
        if (org.forester.archaeopteryx.CircularFirstPaintTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Property dots under auto-hide: ");
        if (org.forester.archaeopteryx.PropertyDotAutoHideTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial label reach: ");
        if (org.forester.archaeopteryx.RadialLabelReachTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rank vocabulary: ");
        if (org.forester.archaeopteryx.RankVocabularyTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rank clades (joint rules): ");
        if (org.forester.archaeopteryx.RankCladesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial branch numbers: ");
        if (org.forester.archaeopteryx.RadialBranchNumberRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree share squeeze: ");
        if (org.forester.archaeopteryx.TreeShareSqueezeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tab close button: ");
        if (org.forester.archaeopteryx.TabCloseButtonTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend interaction survives a paint: ");
        if (org.forester.archaeopteryx.LegendInteractionSurvivesPaintTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Cell grid (the index the occupancy grids share): ");
        if (org.forester.archaeopteryx.CellGridTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Label occupancy grid: ");
        if (org.forester.archaeopteryx.LabelOccupancyTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Large-tree paint shortcuts (culled = unculled, remembered support labels): ");
        if (org.forester.archaeopteryx.LargeTreePaintTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Large-tree whole view (tip dots copied, level of detail): ");
        if (org.forester.archaeopteryx.LargeTreeDetailTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Large tree, root at the top or bottom (skipping the unseen, support values, level of detail): ");
        if (org.forester.archaeopteryx.VerticalLargeTreeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A very large tree seen whole is painted in memory, to the same pixels: ");
        if (org.forester.archaeopteryx.MemoryPaintTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A large tree zoomed in, circular and unrooted: what is out of view is left out, the overview kept: ");
        if (org.forester.archaeopteryx.RadialLargeTreeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A zoom step reads each whole-tree fact once and forgets it: ");
        if (org.forester.archaeopteryx.ZoomStepTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("The scale bar has a band under a root-left tree and a backing in the window: ");
        if (org.forester.archaeopteryx.ScaleBarBandTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A wheel turned by part of a notch zooms or rotates by that part: ");
        if (org.forester.archaeopteryx.WheelTurnTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A zoom or rotation step is shown in in-between frames and ends where the jump ends: ");
        if (org.forester.archaeopteryx.SmoothMoveTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Pinch to zoom: ");
        if (org.forester.archaeopteryx.PinchZoomTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A zoom or a rotation re-derives nothing the tree alone yields: ");
        if (org.forester.archaeopteryx.ViewRefreshTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree height in one pass, bit for bit: ");
        if (org.forester.archaeopteryx.TreeHeightTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Overview level of detail (root left and top): ");
        if (org.forester.archaeopteryx.OverviewLevelOfDetailTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Subtree views: legends and columns of the subtree only: ");
        if (org.forester.archaeopteryx.SubtreeViewLegendsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Collapsed clades: marks at their rows, values keep their colours: ");
        if (org.forester.archaeopteryx.CollapsedMarksAndColorsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Collapsing never changes a number; hidden-only values greyed: ");
        if (org.forester.archaeopteryx.CollapseNumbersTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Cladogram with single-child nodes fitted into its panel: ");
        if (org.forester.archaeopteryx.CladogramSingleChildFitTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rectangular branch numbers give way to tip labels: ");
        if (org.forester.archaeopteryx.NumberVsTipLabelTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Circular tip labels cut to fit stay beside their tips: ");
        if (org.forester.archaeopteryx.RadialCutLabelAnchorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Genome regions (the gene track's model, the joint numbers): ");
        if (org.forester.archaeopteryx.GeneRegionsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Genome regions (the gene track drawn, five layouts): ");
        if (org.forester.archaeopteryx.GeneTrackTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Metadata Fields: the All and None buttons: ");
        if (org.forester.archaeopteryx.MetadataFieldsAllNoneTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Auto-hide crowded branch data + FPS readout: ");
        if (org.forester.archaeopteryx.CrowdedBranchDataTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Layout width budget (tree vs. the tracks beside it): ");
        if (org.forester.archaeopteryx.LayoutWidthBudgetTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA display toggle: ");
        if (org.forester.archaeopteryx.MsaToggleTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Import annotations tool: ");
        if (org.forester.archaeopteryx.ImportAnnotationsToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Import GTDB taxonomy tool: ");
        if (org.forester.archaeopteryx.ImportGtdbToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree history (undo/redo): ");
        if (org.forester.archaeopteryx.TreeHistoryTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Undo/redo tool: ");
        if (org.forester.archaeopteryx.UndoRedoToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend controls tool: ");
        if (org.forester.archaeopteryx.LegendControlsToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node selection tool: ");
        if (org.forester.archaeopteryx.NodeSelectionToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Label extraction resize: ");
        if (org.forester.archaeopteryx.LabelExtractionResizeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Control panel border: ");
        if (org.forester.archaeopteryx.ControlPanelBorderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Algorithm references: ");
        if (org.forester.archaeopteryx.AlgorithmReferencesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Search matching: ");
        if (org.forester.archaeopteryx.SearchMatchingTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Search tool: ");
        if (org.forester.archaeopteryx.SearchToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Search autocomplete: ");
        if (org.forester.archaeopteryx.SearchAutocompleteTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Found/Selected counter: ");
        if (org.forester.archaeopteryx.FoundSelectedCounterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node style editor: ");
        if (org.forester.archaeopteryx.NodeStyleEditorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node style dialog: ");
        if (org.forester.archaeopteryx.NodeStyleDialogTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }        System.out.print("Geologic time scale: ");
        if (org.forester.archaeopteryx.GeologicTimeScaleTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }

        System.out.print("Time axis config: ");
        if (org.forester.archaeopteryx.TimeAxisConfigTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }

        System.out.print("Time tree label: ");
        if (org.forester.archaeopteryx.TimeTreeLabelTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("External-data fit: ");
        if (org.forester.archaeopteryx.ExternalDataFitTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Confidence label: ");
        if (org.forester.archaeopteryx.ConfidenceLabelTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Property legend bar: ");
        if (org.forester.archaeopteryx.PropertyLegendBarTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend placement: ");
        if (org.forester.archaeopteryx.LegendPlacementTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend stacking: ");
        if (org.forester.archaeopteryx.LegendStackingTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Circular scale axis: ");
        if (org.forester.archaeopteryx.CircularScaleAxisTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Connector color: ");
        if (org.forester.archaeopteryx.ConnectorColorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Seq & taxonomy obtainer: ");
        if (org.forester.archaeopteryx.tools.SequenceAndTaxonomyDataObtainerTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Vector graphics export: ");
        if (org.forester.archaeopteryx.VectorGraphicsExporterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Label advance width: ");
        if (org.forester.archaeopteryx.LabelAdvanceWidthTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade annotation report: ");
        if (org.forester.archaeopteryx.CladeAnnotationReportTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rank/source chooser panel: ");
        if (org.forester.archaeopteryx.RankSourcePanelTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Report window: ");
        if (org.forester.archaeopteryx.ReportWindowTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade taxon source (per tab): ");
        if (org.forester.archaeopteryx.CladeTaxonSourceTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Internal taxonomy audit: ");
        if (org.forester.analysis.InternalTaxonomyAuditTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Check Internal Taxa tool: ");
        if (org.forester.archaeopteryx.InternalTaxaCheckToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree panel util: ");
        if (org.forester.archaeopteryx.TreePanelUtilTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NCBI taxonomy lineage service: ");
        if (org.forester.ws.seqdb.NcbiTaxonomyLineageServiceTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxon lineage: ");
        if (org.forester.ws.seqdb.TaxonLineageTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Ancestral taxonomy inference: ");
        if (org.forester.analysis.AncestralTaxonomyInferenceTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("UniProtKB client: ");
        if (org.forester.ws.seqdb.UniProtKbClientTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Accession-aware lineage service: ");
        if (org.forester.ws.seqdb.AccessionAwareLineageServiceTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Label data extractor: ");
        if (org.forester.archaeopteryx.tools.LabelDataExtractorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tip date extractor: ");
        if (org.forester.archaeopteryx.tools.TipDateExtractorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("GTDB taxonomy (parse + apply): ");
        if (org.forester.archaeopteryx.tools.GtdbTaxonomyTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Height date converter (BEAST heights -> calendar dates): ");
        if (org.forester.archaeopteryx.HeightDateConverterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Label date anchor (the shared rule): ");
        if (org.forester.archaeopteryx.LabelDateAnchorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Branch length date converter (Newick time trees): ");
        if (org.forester.archaeopteryx.BranchLengthDateConverterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tip date tool (extract + apply + undo): ");
        if (org.forester.archaeopteryx.TipDateToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Time overlay UX (reconcile + cladogram hint): ");
        if (org.forester.archaeopteryx.TimeOverlayUxTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Triangular nudge (Triangular -> Cladogram): ");
        if (org.forester.archaeopteryx.TriangularNudgeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node data exporter: ");
        if (org.forester.archaeopteryx.tools.NodeDataExporterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node data importer: ");
        if (org.forester.archaeopteryx.tools.NodeDataImporterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Phylogeny-level property round-trip: ");
        if (org.forester.phylogeny.PhylogenyPropertyRoundTripTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Re-rooting keeps branch properties on their branch: ");
        if (org.forester.phylogeny.RerootedBranchPropertiesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Re-rooting leaves no stale support, colour or width on a branch: ");
        if (org.forester.phylogeny.RerootedBranchDataTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A node merged into its child hands down its branch events: ");
        if (org.forester.phylogeny.MergedBranchEventsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Mutations read as branch events (Auspice JSON, bracket annotations): ");
        if (org.forester.io.parsers.util.BranchEventsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("A deletion inside a subtree view states no branch event twice: ");
        if (org.forester.archaeopteryx.DeleteInViewEventsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Branch events drawn along the branches, on the hover card and in the search: ");
        if (org.forester.archaeopteryx.BranchEventDrawingTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Color Branches (the Color-by field paints the branches): ");
        if (org.forester.archaeopteryx.ColorBranchesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Search tips (the tips a search speaks for; narrowing a tree to some of its tips): ");
        if (org.forester.archaeopteryx.SearchTipsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Show Only Matches (the search as a filter): ");
        if (org.forester.archaeopteryx.ShowOnlyMatchesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Show Only Matches (legend rows, count click, date sliders, figure): ");
        if (org.forester.archaeopteryx.ShowOnlyShortcutsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree from Tips Shown (name, provenance, cut, button): ");
        if (org.forester.archaeopteryx.FilteredTreeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tooltips (every one in sentence case): ");
        if (org.forester.archaeopteryx.TooltipSentenceCaseTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Circular layout (a leader to the ring only where a label is drawn): ");
        if (org.forester.archaeopteryx.RingLeaderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("External node deletion (order-independent root length): ");
        if (org.forester.phylogeny.ExternalNodeDeletionTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree app property (phylogeny-level storage): ");
        if (org.forester.archaeopteryx.tools.TreeAppPropertyTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Representative tip selector: ");
        if (org.forester.archaeopteryx.tools.RepresentativeTipSelectorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NCBI sequence client: ");
        if (org.forester.ws.seqdb.NcbiSequenceClientTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Sequence & taxonomy resolver: ");
        if (org.forester.ws.seqdb.SequenceTaxonomyResolverTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy disk cache: ");
        if (org.forester.ws.seqdb.TaxonomyDiskCacheTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Bundled default font: ");
        if (org.forester.archaeopteryx.FontResourcesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Font size control: ");
        if (org.forester.archaeopteryx.FontSizeControlTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node support symbol: ");
        if (org.forester.archaeopteryx.NodeSupportSymbolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rank legend: ");
        if (org.forester.archaeopteryx.RankLegendTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Collapsed clade rules (rows, name, label, colour): ");
        if (org.forester.archaeopteryx.CollapsedCladeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Collapsed clade display (wedge, rows, label, all layouts): ");
        if (org.forester.archaeopteryx.CollapsedCladeRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Internal taxonomy key: ");
        if (org.forester.archaeopteryx.InternalTaxaKeyRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Internal label placement: ");
        if (org.forester.archaeopteryx.InternalLabelPlacementTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Internal taxonomy dedup: ");
        if (org.forester.archaeopteryx.InternalTaxonomyDedupTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Italic scientific names: ");
        if (org.forester.archaeopteryx.ItalicScientificNamesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Export resolution: ");
        if (org.forester.archaeopteryx.ExportResolutionTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Export size spec: ");
        if (org.forester.archaeopteryx.ExportSizeSpecTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fixed export size: ");
        if (org.forester.archaeopteryx.FixedExportSizeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy species-tree builder: ");
        if (org.forester.archaeopteryx.tools.TaxonomySpeciesTreeBuilderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy reconciliation (end-to-end): ");
        if (org.forester.archaeopteryx.TaxonomyReconciliationTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Collapse menu font: ");
        if (org.forester.archaeopteryx.CollapseMenuFontTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Menu tooltips: ");
        if (org.forester.archaeopteryx.MenuTooltipsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Settings dialog: ");
        if (org.forester.archaeopteryx.SettingsDialogTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Representative tips tool: ");
        if (org.forester.archaeopteryx.RepresentativeTipsToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Confidence render (NaN): ");
        if (org.forester.archaeopteryx.ConfidenceRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Collapsed clade confidence: ");
        if (org.forester.archaeopteryx.CollapsedCladeConfidenceTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Min-confidence fraction render: ");
        if (org.forester.archaeopteryx.MinConfidenceFractionRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree info (name/description) edit: ");
        if (org.forester.archaeopteryx.TreePropertiesEditTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Show-tree-name toggle render: ");
        if (org.forester.archaeopteryx.ShowTreeNameRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree name keeps its room in a fixed-size export: ");
        if (org.forester.archaeopteryx.TreeNameRoomTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Viewport scroll mode (no-jitter): ");
        if (org.forester.archaeopteryx.ViewportScrollModeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Found-branch PDF export: ");
        if (org.forester.archaeopteryx.FoundBranchExportTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend drag: ");
        if (org.forester.archaeopteryx.LegendDragTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend click/drag discrimination: ");
        if (org.forester.archaeopteryx.LegendClickDragTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Pan on press (not started until drag): ");
        if (org.forester.archaeopteryx.PanOnPressTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("File menu keyboard accelerators: ");
        if (org.forester.archaeopteryx.MenuAcceleratorTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Image selection (clipboard transferable): ");
        if (org.forester.archaeopteryx.ImageSelectionTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Copy image to clipboard: ");
        if (org.forester.archaeopteryx.ClipboardImageTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("White image background for export/clipboard: ");
        if (org.forester.archaeopteryx.ExportBackgroundTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy / node-name label overlap: ");
        if (org.forester.archaeopteryx.TaxonomyNodeLabelOverlapTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Reset to Defaults: ");
        if (org.forester.archaeopteryx.ResetToDefaultsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Embedding host: ");
        if (org.forester.test.EmbeddingHostTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Embedded viewer (host's look and feel, saved state, end(), radial tab): ");
        if (org.forester.archaeopteryx.EmbeddedViewerTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Keyboard shortcuts reference: ");
        if (org.forester.archaeopteryx.KeyboardShortcutsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Size-by property (scale + render): ");
        if (org.forester.archaeopteryx.PropertySizeScaleTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Demo trees (gallery parses + shape): ");
        if (org.forester.archaeopteryx.DemoTreesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Scale axis (render): ");
        if (org.forester.archaeopteryx.ScaleAxisRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Geologic time axis (render): ");
        if (org.forester.archaeopteryx.GeologicAxisRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Time axis per tree: ");
        if (org.forester.archaeopteryx.TimeAxisPerTreeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node age HPD bars (render): ");
        if (org.forester.archaeopteryx.HpdBarRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fossil range bars (render): ");
        if (org.forester.archaeopteryx.FossilRangeBarRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Demo README counts (as a user sees them, at the window size quoted and 20 px either side): ");
        if (org.forester.archaeopteryx.DemoReadmeCountsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Demo Trees gallery: ");
        if (org.forester.archaeopteryx.DemoTreesGalleryTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("JSON parser: ");
        if (org.forester.io.parsers.json.JsonParserTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Auspice/Nextstrain JSON parser: ");
        if (org.forester.io.parsers.json.AuspiceJsonParserTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nextstrain branch mode (time<->divergence): ");
        if (org.forester.archaeopteryx.NextstrainBranchModeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("File-chooser filters (JSON): ");
        if (org.forester.archaeopteryx.FileFilterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Ancestral-state pies (render): ");
        if (org.forester.archaeopteryx.AncestralPieRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial node content (render): ");
        if (org.forester.archaeopteryx.RadialNodeContentRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial interaction (render): ");
        if (org.forester.archaeopteryx.RadialInteractionTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Radial zoom-cluster controls: ");
        if (org.forester.archaeopteryx.RadialZoomControlTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Order (ladderize) button toggle: ");
        if (org.forester.archaeopteryx.OrderButtonToggleTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Equalizer activity icon: ");
        if (org.forester.archaeopteryx.EqualizerIconTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Theme toggle (sun/moon) icon: ");
        if (org.forester.archaeopteryx.ThemeToggleIconTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree layout / display-type glyphs: ");
        if (org.forester.archaeopteryx.TreeGlyphIconTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade level ordering: ");
        if (org.forester.archaeopteryx.CladeLevelTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade hue banding: ");
        if (org.forester.archaeopteryx.CladeHuePaletteTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nested clade levels (render): ");
        if (org.forester.archaeopteryx.CladeLevelsRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clade legend sections: ");
        if (org.forester.archaeopteryx.CladeLegendSectionsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("aptx_render and the saved figure (layout, flags win, -nofigure): ");
        if (org.forester.archaeopteryx.AptxRenderFigureTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Command-line figure rendering (aptx_render): ");
        if (org.forester.archaeopteryx.AptxRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Focus glow on the hovered node (with and without Shift): ");
        if (org.forester.archaeopteryx.FocusGlowRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Malformed protein domains ignored, not fatal: ");
        if (org.forester.archaeopteryx.MalformedDomainTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Control-button glyphs (rotate / navigate / uncollapse): ");
        if (org.forester.archaeopteryx.ControlButtonIconTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Per-tab view state (orientation + display data): ");
        if (org.forester.archaeopteryx.PerTabViewStateTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Control-panel layout buttons: ");
        if (org.forester.archaeopteryx.LayoutButtonsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Hide control panel: ");
        if (org.forester.archaeopteryx.HideControlPanelTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Full screen: ");
        if (org.forester.archaeopteryx.FullScreenTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Process menu animation: ");
        if (org.forester.archaeopteryx.ProcessMenuAnimationTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram linker: ");
        if (org.forester.archaeopteryx.TanglegramLinkerTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram association: ");
        if (org.forester.archaeopteryx.TanglegramAssociationTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram panel (render): ");
        if (org.forester.archaeopteryx.TanglegramPanelRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram tool: ");
        if (org.forester.archaeopteryx.TanglegramToolTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram untangler: ");
        if (org.forester.archaeopteryx.TanglegramUntanglerTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram coloring: ");
        if (org.forester.archaeopteryx.TanglegramColoringTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tanglegram export: ");
        if (org.forester.archaeopteryx.TanglegramExporterTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Zebra stripes (render): ");
        if (org.forester.archaeopteryx.ZebraStripeRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Break long branches (render): ");
        if (org.forester.archaeopteryx.BreakLongBranchRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain architectures vertical (render): ");
        if (org.forester.archaeopteryx.DomainArchitectureVerticalRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain display (flat render, glow, label modes + legend): ");
        if (org.forester.archaeopteryx.DomainRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain fit in subtree / root-edge (no right-edge clip): ");
        if (org.forester.archaeopteryx.DomainSubtreeFitTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Matrix column dendrogram (render): ");
        if (org.forester.archaeopteryx.MatrixDendrogramRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Annotation cell rollover: ");
        if (org.forester.archaeopteryx.AnnotationCellHoverTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend in its own column: ");
        if (org.forester.archaeopteryx.LegendColumnTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend keeps its column on a small page: ");
        if (org.forester.archaeopteryx.LegendSmallPageTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Legend strip below the tree on a small page: ");
        if (org.forester.archaeopteryx.LegendStripTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("One legend where two would repeat each other: ");
        if (org.forester.archaeopteryx.LegendRepeatTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Annotation columns narrowed on a small page: ");
        if (org.forester.archaeopteryx.AnnotationColumnsSmallPageTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fixed-size export independent of the window: ");
        if (org.forester.archaeopteryx.ExportStartStateTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Window label fit settles: ");
        if (org.forester.archaeopteryx.WindowLabelFitTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Names give way (internal, bars, brackets): ");
        if (org.forester.archaeopteryx.NamesGiveWayTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fixed-size export: labels sized to the rows: ");
        if (org.forester.archaeopteryx.ExportRowsFitTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fixed-size export: the domain track fits the page: ");
        if (org.forester.archaeopteryx.ExportDomainTrackTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fixed-size circular export: tree, labels and rings fit: ");
        if (org.forester.archaeopteryx.CircularExportFitTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clustergram layout (render): ");
        if (org.forester.archaeopteryx.ClustergramRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Heat-map matrix (render): ");
        if (org.forester.archaeopteryx.HeatmapMatrixRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Symbol column (render): ");
        if (org.forester.archaeopteryx.SymbolColumnRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clustergram preset: ");
        if (org.forester.archaeopteryx.ClustergramPresetTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Reverse tip order (render + hit-test): ");
        if (org.forester.archaeopteryx.ReverseTipOrderRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Root-on-top/bottom orientation (render + hit-test): ");
        if (org.forester.archaeopteryx.OrientationRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Root-on-top/bottom orientation (zoom controls): ");
        if (org.forester.archaeopteryx.OrientationZoomControlTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Root-on-top/bottom orientation (overview thumbnail): ");
        if (org.forester.archaeopteryx.OrientationOverviewTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Search emphasis (bold + dim render): ");
        if (org.forester.archaeopteryx.SearchEmphasisRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Pulse found nodes (halo render + anim + lifecycle): ");
        if (org.forester.archaeopteryx.PulseFoundNodesRenderTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Search hit step-through (next/prev, wrap, collapsed target): ");
        if (org.forester.archaeopteryx.SearchStepThroughTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Directory preferences (open/save/export round-trip): ");
        if (org.forester.archaeopteryx.DirectoryPreferencesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Persistent per-purpose directories (separation + fallback): ");
        if (org.forester.archaeopteryx.PersistentDirectoriesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("About/Help (trimmed sections, bundled logo, GitHub links): ");
        if (org.forester.archaeopteryx.AboutDialogTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree-style removal (Curved/Convex gone, stale value tolerated): ");
        if (org.forester.archaeopteryx.TreeStyleRemovalTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Color-by palette default (seed + write-back): ");
        if (org.forester.archaeopteryx.ColorPaletteDefaultTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("GUI display preferences persistence: ");
        if (org.forester.archaeopteryx.GuiPreferencesTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MAD support cleared: ");
        if (org.forester.archaeopteryx.MadSupportClearedTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rooting guards (GUI): ");
        if (org.forester.archaeopteryx.RootingGuardsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Best clock root: ");
        if (org.forester.archaeopteryx.ClockRootTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Sub/super tree buttons: ");
        if (org.forester.archaeopteryx.SubSuperTreeButtonsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tab context menu: ");
        if (org.forester.archaeopteryx.TabContextMenuTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Display data checkboxes: ");
        if (org.forester.archaeopteryx.DisplayDataCheckboxTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Aptx util: ");
        if (org.forester.archaeopteryx.AptxUtilTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Configuration: ");
        if (org.forester.archaeopteryx.ConfigurationTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree color scheme: ");
        if (org.forester.archaeopteryx.TreeColorSchemeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Protein id: ");
        if (!testProteinId()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Species: ");
        if (!testSpecies()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Basic domain: ");
        if (!testBasicDomain()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Basic protein: ");
        if (!testBasicProtein()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Common prefix: ");
        if (!testCommonPrefix()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Common prefix sep: ");
        if (!testCommonPrefixSep()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Contains prefix: ");
        if (!testContainsPrefix()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Sequence writer: ");
        if (testSequenceWriter()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Sequence id parsing: ");
        if (testSequenceIdParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("UniProtKB id extraction: ");
        if (Test.testExtractUniProtKbProteinSeqIdentifier()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Hmmscan output parser: ");
        if (testHmmscanOutputParser()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Overlap removal: ");
        if (!org.forester.test.Test.testOverlapRemoval()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Engulfing overlap removal: ");
        if (!Test.testEngulfingOverlapRemoval()) {
            System.out.println("failed.");
            failed++;
        } else {
            succeeded++;
        }
        System.out.println("OK.");
        System.out.print("Taxonomy data extraction: ");
        if (Test.testExtractTaxonomyDataFromNodeName()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy code extraction: ");
        if (Test.testExtractTaxonomyCodeFromNodeName()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("SN extraction: ");
        if (Test.testExtractSNFromNodeName()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Taxonomy extraction (general): ");
        if (Test.testTaxonomyExtraction()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Uri for Aptx web sequence accession: ");
        if (Test.testCreateUriForSeqWeb()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Basic node construction and parsing of NHX (node level): ");
        if (Test.testNHXNodeParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node construction and parsing of NHX (node level): ");
        if (Test.testNHXNodeParsing2()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NHX parsing iterating: ");
        if (Test.testNHParsingIter()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NH parsing: ");
        if (Test.testNHParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NH parsing - special chars: ");
        if (Test.testNHParsingSpecialChars()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Conversion to NHX (node level): ");
        if (Test.testNHXconversion()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NHX parsing: ");
        if (Test.testNHXParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NHX parsing with quotes: ");
        if (Test.testNHXParsingQuotes()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("NHX parsing (MrBayes): ");
        if (Test.testNHXParsingMB()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus characters parsing: ");
        if (Test.testNexusCharactersParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus tree parsing iterating: ");
        if (Test.testNexusTreeParsingIterating()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus tree parsing: ");
        if (Test.testNexusTreeParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus tree + alignment parsing: ");
        if (Test.testNexusTreeAndAlignment()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("phyloXML namespace header: ");
        if (testPhyloXmlNamespaceHeader()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Branch-length layout (time<->divergence): ");
        if (org.forester.archaeopteryx.BranchLengthLayoutTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clock plot (date against divergence, a line through the tips): ");
        if (org.forester.archaeopteryx.ClockPlotTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Clock plot window (linked to the tree): ");
        if (org.forester.archaeopteryx.ClockPlotWindowTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("BEAST branch mode (Time | Div on the demo pair): ");
        if (org.forester.archaeopteryx.BeastBranchModeTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node data: a date of zero is a date: ");
        if (org.forester.phylogeny.data.NodeDataDateTest.test()) {
            System.out.println("OK.");
            succeeded++;
        }
        else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus export spec compliance: ");
        if (Test.testNexusExportSpecCompliance()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus quoted-label un-doubling: ");
        if (Test.testNexusQuotedLabels()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus TAXLABELS index heuristic: ");
        if (Test.testNexusTaxlabelsIndices()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("BEAST annotation parsing: ");
        if (org.forester.io.parsers.nhx.BeastAnnotationParserTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Parser by file name and first line: ");
        if (org.forester.io.parsers.util.ParserUtilsTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Bracket annotation normalizing: ");
        if (org.forester.io.parsers.nhx.BracketAnnotationNormalizerTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus taxlabel annotations: ");
        if (org.forester.io.parsers.nexus.NexusTaxlabelAnnotationTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus tree parsing (translating): ");
        if (Test.testNexusTreeParsingTranslating()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus matrix parsing: ");
        if (Test.testNexusMatrixParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Basic phyloXML parsing: ");
        if (Test.testBasicPhyloXMLparsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Basic phyloXML parsing (validating against schema): ");
        if (testBasicPhyloXMLparsingValidating()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("phyloXML parsing (validating against schema): ");
        if (testPhyloXMLparsingValidating()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Roundtrip phyloXML parsing (validating against schema): ");
        if (Test.testBasicPhyloXMLparsingRoundtrip()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("phyloXML Distribution Element: ");
        if (Test.testPhyloXMLparsingOfDistributionElement()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tol XML parsing: ");
        if (Test.testBasicTolXMLparsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("UTF-8 parsing from file: ");
        if (Test.testUTF8ParsingFromFile()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Copying of node data: ");
        if (Test.testCopyOfNodeData()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree copy: ");
        if (Test.testTreeCopy()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Basic tree methods: ");
        if (Test.testBasicTreeMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree methods: ");
        if (Test.testTreeMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Phylogeny methods:");
        if (Test.testPhylogenyMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Postorder Iterator: ");
        if (Test.testPostOrderIterator()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Preorder Iterator: ");
        if (Test.testPreOrderIterator()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Levelorder Iterator: ");
        if (Test.testLevelOrderIterator()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Re-id methods: ");
        if (Test.testReIdMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Methods on last external nodes: ");
        if (Test.testLastExternalNodeMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Methods on external nodes: ");
        if (Test.testExternalNodeRelatedMethods()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Deletion of external nodes: ");
        if (Test.testDeletionOfExternalNodes()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Subtree deletion: ");
        if (Test.testSubtreeDeletion()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Phylogeny branch: ");
        if (Test.testPhylogenyBranch()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rerooting: ");
        if (Test.testRerooting()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Mipoint rooting: ");
        if (Test.testMidpointrooting()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rootedness declared by the file: ");
        if (Test.testRootednessDeclared()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Re-rooting rules: ");
        if (org.forester.archaeopteryx.RerootingTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Domain rollover: ");
        if (org.forester.archaeopteryx.DomainHoverTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Tree as ASCII: ");
        if (org.forester.phylogeny.PhylogenyAsciiTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("An export does not aim the hit-tests at its own canvas: ");
        if (org.forester.archaeopteryx.RadialExportGeometryTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Zero is a value, not an absence: ");
        if (org.forester.archaeopteryx.ZeroValueDisplayTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus/phyloXML round trips: ");
        if (org.forester.io.writers.NexusPhyloXmlRoundTripTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Nexus sequence export: ");
        if (org.forester.io.writers.NexusSequenceExportTest.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MAD rooting: ");
        if (Test.testMADrooting()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Rounding: ");
        if (Test.testRound()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Node removal: ");
        if (Test.testNodeRemoval()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Support count: ");
        if (Test.testSupportCount()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Support transfer: ");
        if (Test.testSupportTransfer()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Finding of LCA: ");
        if (Test.testGetLCA()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Finding of LCA 2: ");
        if (Test.testGetLCA2()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Calculation of distance between nodes: ");
        if (Test.testGetDistance()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Descriptive statistics: ");
        if (Test.testDescriptiveStatistics()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Data objects and methods: ");
        if (Test.testDataObjects()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Properties map: ");
        if (Test.testPropertiesMap()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("SDIse: ");
        if (Test.testSDIse()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("SDIunrooted: ");
        if (Test.testSDIunrooted()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("GSDI: ");
        if (TestGSDI.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("RIO: ");
        if (TestRIO.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Phylogeny reconstruction:");
        System.out.println();
        if (TestPhylogenyReconstruction.test(new File(PATH_TO_TEST_DATA))) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Analysis of domain architectures: ");
        System.out.println();
        if (TestSurfacing.test(new File(PATH_TO_TEST_DATA))) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("GO: ");
        System.out.println();
        if (TestGo.test(new File(PATH_TO_TEST_DATA))) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Modeling tools: ");
        if (TestPccx.test()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Split Matrix strict: ");
        if (Test.testSplitStrict()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Split Matrix: ");
        if (Test.testSplit()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Confidence Assessor: ");
        if (Test.testConfidenceAssessor()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Basic table: ");
        if (Test.testBasicTable()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("General table: ");
        if (Test.testGeneralTable()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Amino acid sequence: ");
        if (Test.testAminoAcidSequence()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("General MSA parser: ");
        if (Test.testGeneralMsaParser()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Fasta parser for msa: ");
        if (Test.testFastaParser()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Creation of balanced phylogeny: ");
        if (Test.testCreateBalancedPhylogeny()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Genbank accessor parsing: ");
        if (Test.testGenbankAccessorParsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        String path = "";
        final String os = ForesterUtil.OS_NAME.toLowerCase();
        if ((os.indexOf("mac") >= 0) && (os.indexOf("os") > 0)) {
            path = "/usr/local/bin/mafft";
        } else if (os.indexOf("win") >= 0) {
            path = "C:\\Program Files\\mafft-win\\mafft.bat";
        } else {
            path = "mafft";
            if (!MsaInferrer.isInstalled(path)) {
                path = "/usr/bin/mafft";
            }
            if (!MsaInferrer.isInstalled(path)) {
                path = "/usr/local/bin/mafft";
            }
        }
        if (MsaInferrer.isInstalled(path)) {
            System.out.print("MAFFT (external program): ");
            if (Test.testMafft(path)) {
                System.out.println("OK.");
                succeeded++;
            } else {
                System.out.println("failed [will not count towards failed tests]");
            }
        }
        System.out.print("Next nodes with collapsed: ");
        if (Test.testNextNodeWithCollapsing()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Simple MSA quality: ");
        if (Test.testMsaQualityMethod()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("Deleteable MSA: ");
        if (Test.testDeleteableMsa()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }
        System.out.print("MSA entropy: ");
        if (Test.testMsaEntropy()) {
            System.out.println("OK.");
            succeeded++;
        } else {
            System.out.println("failed.");
            failed++;
        }


        System.out.println();
        final Runtime rt = java.lang.Runtime.getRuntime();
        final long free_memory = rt.freeMemory() / 1000000;
        final long total_memory = rt.totalMemory() / 1000000;
        System.out.println("Running time    : " + (new Date().getTime() - start_time) + "ms " + "(free memory: "
                + free_memory + "MB, total memory: " + total_memory + "MB)");
        System.out.println();
        System.out.println("Successful tests: " + succeeded);
        System.out.println("Failed     tests: " + failed);
        System.out.println();
        if (failed < 1) {
            System.out.println("OK.");
        } else {
            System.out.println("Not OK.");
        }
    }

    private static boolean testEngulfingOverlapRemoval() {
        try {
            final Domain d0 = new BasicDomain("d0", 0, 8, (short) 1, (short) 1, 0.1, 1);
            final Domain d1 = new BasicDomain("d1", 0, 1, (short) 1, (short) 1, 0.1, 1);
            final Domain d2 = new BasicDomain("d2", 0, 2, (short) 1, (short) 1, 0.1, 1);
            final Domain d3 = new BasicDomain("d3", 7, 8, (short) 1, (short) 1, 0.1, 1);
            final Domain d4 = new BasicDomain("d4", 7, 9, (short) 1, (short) 1, 0.1, 1);
            final Domain d5 = new BasicDomain("d4", 0, 9, (short) 1, (short) 1, 0.1, 1);
            final Domain d6 = new BasicDomain("d4", 4, 5, (short) 1, (short) 1, 0.1, 1);
            final List<Boolean> covered = new ArrayList<>();
            covered.add(true); // 0
            covered.add(false); // 1
            covered.add(true); // 2
            covered.add(false); // 3
            covered.add(true); // 4
            covered.add(true); // 5
            covered.add(false); // 6
            covered.add(true); // 7
            covered.add(true); // 8
            if (ForesterUtil.isEngulfed(d0, covered)) {
                return false;
            }
            if (ForesterUtil.isEngulfed(d1, covered)) {
                return false;
            }
            if (ForesterUtil.isEngulfed(d2, covered)) {
                return false;
            }
            if (!ForesterUtil.isEngulfed(d3, covered)) {
                return false;
            }
            if (ForesterUtil.isEngulfed(d4, covered)) {
                return false;
            }
            if (ForesterUtil.isEngulfed(d5, covered)) {
                return false;
            }
            if (!ForesterUtil.isEngulfed(d6, covered)) {
                return false;
            }
            final Domain a = new BasicDomain("a", 0, 10, (short) 1, (short) 1, 0.1, 1);
            final Domain b = new BasicDomain("b", 8, 20, (short) 1, (short) 1, 0.2, 1);
            final Domain c = new BasicDomain("c", 15, 16, (short) 1, (short) 1, 0.3, 1);
            final Protein abc = new BasicProtein("abc", "nemve", 0);
            abc.addProteinDomain(a);
            abc.addProteinDomain(b);
            abc.addProteinDomain(c);
            final Protein abc_r1 = ForesterUtil.removeOverlappingDomains(3, false, abc);
            final Protein abc_r2 = ForesterUtil.removeOverlappingDomains(3, true, abc);
            if (abc.getNumberOfProteinDomains() != 3) {
                return false;
            }
            if (abc_r1.getNumberOfProteinDomains() != 3) {
                return false;
            }
            if (abc_r2.getNumberOfProteinDomains() != 2) {
                return false;
            }
            if (!abc_r2.getProteinDomain(0).getDomainId().equals("a")) {
                return false;
            }
            if (!abc_r2.getProteinDomain(1).getDomainId().equals("b")) {
                return false;
            }
            final Domain d = new BasicDomain("d", 0, 10, (short) 1, (short) 1, 0.1, 1);
            final Domain e = new BasicDomain("e", 8, 20, (short) 1, (short) 1, 0.3, 1);
            final Domain f = new BasicDomain("f", 15, 16, (short) 1, (short) 1, 0.2, 1);
            final Protein def = new BasicProtein("def", "nemve", 0);
            def.addProteinDomain(d);
            def.addProteinDomain(e);
            def.addProteinDomain(f);
            final Protein def_r1 = ForesterUtil.removeOverlappingDomains(5, false, def);
            final Protein def_r2 = ForesterUtil.removeOverlappingDomains(5, true, def);
            if (def.getNumberOfProteinDomains() != 3) {
                return false;
            }
            if (def_r1.getNumberOfProteinDomains() != 3) {
                return false;
            }
            if (def_r2.getNumberOfProteinDomains() != 3) {
                return false;
            }
            if (!def_r2.getProteinDomain(0).getDomainId().equals("d")) {
                return false;
            }
            if (!def_r2.getProteinDomain(1).getDomainId().equals("f")) {
                return false;
            }
            if (!def_r2.getProteinDomain(2).getDomainId().equals("e")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testOverlapRemoval() {
        try {
            final Domain d0 = new BasicDomain("d0", (short) 2, (short) 5, (short) 1, (short) 1, 0.1, 1);
            final Domain d1 = new BasicDomain("d1", (short) 7, (short) 10, (short) 1, (short) 1, 0.1, 1);
            final Domain d2 = new BasicDomain("d2", (short) 0, (short) 20, (short) 1, (short) 1, 0.1, 1);
            final Domain d3 = new BasicDomain("d3", (short) 9, (short) 10, (short) 1, (short) 1, 0.1, 1);
            final Domain d4 = new BasicDomain("d4", (short) 7, (short) 8, (short) 1, (short) 1, 0.1, 1);
            final List<Boolean> covered = new ArrayList<>();
            covered.add(true); // 0
            covered.add(false); // 1
            covered.add(true); // 2
            covered.add(false); // 3
            covered.add(true); // 4
            covered.add(true); // 5
            covered.add(false); // 6
            covered.add(true); // 7
            covered.add(true); // 8
            if (ForesterUtil.calculateOverlap(d0, covered) != 3) {
                return false;
            }
            if (ForesterUtil.calculateOverlap(d1, covered) != 2) {
                return false;
            }
            if (ForesterUtil.calculateOverlap(d2, covered) != 6) {
                return false;
            }
            if (ForesterUtil.calculateOverlap(d3, covered) != 0) {
                return false;
            }
            if (ForesterUtil.calculateOverlap(d4, covered) != 2) {
                return false;
            }
            final Domain a = new BasicDomain("a", (short) 2, (short) 5, (short) 1, (short) 1, 1, -1);
            final Domain b = new BasicDomain("b", (short) 2, (short) 10, (short) 1, (short) 1, 0.1, -1);
            final Protein ab = new BasicProtein("ab", "varanus", 0);
            ab.addProteinDomain(a);
            ab.addProteinDomain(b);
            final Protein ab_s0 = ForesterUtil.removeOverlappingDomains(3, false, ab);
            if (ab.getNumberOfProteinDomains() != 2) {
                return false;
            }
            if (ab_s0.getNumberOfProteinDomains() != 1) {
                return false;
            }
            if (!ab_s0.getProteinDomain(0).getDomainId().equals("b")) {
                return false;
            }
            final Protein ab_s1 = ForesterUtil.removeOverlappingDomains(4, false, ab);
            if (ab.getNumberOfProteinDomains() != 2) {
                return false;
            }
            if (ab_s1.getNumberOfProteinDomains() != 2) {
                return false;
            }
            final Domain c = new BasicDomain("c", (short) 20000, (short) 20500, (short) 1, (short) 1, 10, 1);
            final Domain d = new BasicDomain("d",
                    (short) 10000,
                    (short) 10500,
                    (short) 1,
                    (short) 1,
                    0.0000001,
                    1);
            final Domain e = new BasicDomain("e",
                    (short) 5000,
                    (short) 5500,
                    (short) 1,
                    (short) 1,
                    0.0001,
                    1);
            final Protein cde = new BasicProtein("cde", "varanus", 0);
            cde.addProteinDomain(c);
            cde.addProteinDomain(d);
            cde.addProteinDomain(e);
            final Protein cde_s0 = ForesterUtil.removeOverlappingDomains(0, false, cde);
            if (cde.getNumberOfProteinDomains() != 3) {
                return false;
            }
            if (cde_s0.getNumberOfProteinDomains() != 3) {
                return false;
            }
            final Domain f = new BasicDomain("f", (short) 10, (short) 20, (short) 1, (short) 1, 10, 1);
            final Domain g = new BasicDomain("g", (short) 10, (short) 20, (short) 1, (short) 1, 0.01, 1);
            final Domain h = new BasicDomain("h", (short) 10, (short) 20, (short) 1, (short) 1, 0.0001, 1);
            final Domain i = new BasicDomain("i", (short) 10, (short) 20, (short) 1, (short) 1, 0.5, 1);
            final Domain i2 = new BasicDomain("i", (short) 5, (short) 30, (short) 1, (short) 1, 0.5, 10);
            final Protein fghi = new BasicProtein("fghi", "varanus", 0);
            fghi.addProteinDomain(f);
            fghi.addProteinDomain(g);
            fghi.addProteinDomain(h);
            fghi.addProteinDomain(i);
            fghi.addProteinDomain(i);
            fghi.addProteinDomain(i);
            fghi.addProteinDomain(i2);
            final Protein fghi_s0 = ForesterUtil.removeOverlappingDomains(10, false, fghi);
            if (fghi.getNumberOfProteinDomains() != 7) {
                return false;
            }
            if (fghi_s0.getNumberOfProteinDomains() != 1) {
                return false;
            }
            if (!fghi_s0.getProteinDomain(0).getDomainId().equals("h")) {
                return false;
            }
            final Protein fghi_s1 = ForesterUtil.removeOverlappingDomains(11, false, fghi);
            if (fghi.getNumberOfProteinDomains() != 7) {
                return false;
            }
            if (fghi_s1.getNumberOfProteinDomains() != 7) {
                return false;
            }
            final Domain j = new BasicDomain("j", (short) 10, (short) 20, (short) 1, (short) 1, 10, 1);
            final Domain k = new BasicDomain("k", (short) 10, (short) 20, (short) 1, (short) 1, 0.01, 1);
            final Domain l = new BasicDomain("l", (short) 10, (short) 20, (short) 1, (short) 1, 0.0001, 1);
            final Domain m = new BasicDomain("m", (short) 10, (short) 20, (short) 1, (short) 4, 0.5, 1);
            final Domain m0 = new BasicDomain("m", (short) 10, (short) 20, (short) 2, (short) 4, 0.5, 1);
            final Domain m1 = new BasicDomain("m", (short) 10, (short) 20, (short) 3, (short) 4, 0.5, 1);
            final Domain m2 = new BasicDomain("m", (short) 5, (short) 30, (short) 4, (short) 4, 0.5, 10);
            final Protein jklm = new BasicProtein("jklm", "varanus", 0);
            jklm.addProteinDomain(j);
            jklm.addProteinDomain(k);
            jklm.addProteinDomain(l);
            jklm.addProteinDomain(m);
            jklm.addProteinDomain(m0);
            jklm.addProteinDomain(m1);
            jklm.addProteinDomain(m2);
            final Protein jklm_s0 = ForesterUtil.removeOverlappingDomains(10, false, jklm);
            if (jklm.getNumberOfProteinDomains() != 7) {
                return false;
            }
            if (jklm_s0.getNumberOfProteinDomains() != 1) {
                return false;
            }
            if (!jklm_s0.getProteinDomain(0).getDomainId().equals("l")) {
                return false;
            }
            final Protein jklm_s1 = ForesterUtil.removeOverlappingDomains(11, false, jklm);
            if (jklm.getNumberOfProteinDomains() != 7) {
                return false;
            }
            if (jklm_s1.getNumberOfProteinDomains() != 7) {
                return false;
            }
            final Domain only = new BasicDomain("only", (short) 5, (short) 30, (short) 4, (short) 4, 0.5, 10);
            final Protein od = new BasicProtein("od", "varanus", 0);
            od.addProteinDomain(only);
            final Protein od_s0 = ForesterUtil.removeOverlappingDomains(0, false, od);
            if (od.getNumberOfProteinDomains() != 1) {
                return false;
            }
            if (od_s0.getNumberOfProteinDomains() != 1) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }


    private final static Phylogeny createPhylogeny(final String nhx) throws IOException {
        final Phylogeny p = ParserBasedPhylogenyFactory.getInstance().create(nhx, new NHXParser())[0];
        return p;
    }

    private final static Event getEvent(final Phylogeny p, final String n1, final String n2) {
        return PhylogenyMethods.calculateLCA(p.getNode(n1), p.getNode(n2)).getNodeData().getEvent();
    }

    private static boolean testAminoAcidSequence() {
        try {
            final MolecularSequence aa1 = BasicSequence.createAaSequence("aa1", "aAklm-?xX*z$#");
            if (aa1.getLength() != 13) {
                return false;
            }
            if (aa1.getResidueAt(0) != 'A') {
                return false;
            }
            if (aa1.getResidueAt(2) != 'K') {
                return false;
            }
            if (!new String(aa1.getMolecularSequence()).equals("AAKLM-XXX*ZXX")) {
                return false;
            }
            final MolecularSequence aa2 = BasicSequence.createAaSequence("aa3", "ARNDCQEGHILKMFPSTWYVX*-BZOJU");
            if (!new String(aa2.getMolecularSequence()).equals("ARNDCQEGHILKMFPSTWYVX*-BZOXU")) {
                return false;
            }
            final MolecularSequence dna1 = BasicSequence.createDnaSequence("dna1", "ACGTUX*-?RYMKWSN");
            if (!new String(dna1.getMolecularSequence()).equals("ACGTNN*-NRYMKWSN")) {
                return false;
            }
            final MolecularSequence rna1 = BasicSequence.createRnaSequence("rna1", "..ACGUTX*-?RYMKWSN");
            if (!new String(rna1.getMolecularSequence()).equals("--ACGUNN*-NRYMKWSN")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testBasicDomain() {
        try {
            final Domain pd = new BasicDomain("id", 23, 25, (short) 1, (short) 4, 0.1, -12);
            if (!pd.getDomainId().equals("id")) {
                return false;
            }
            if (pd.getNumber() != 1) {
                return false;
            }
            if (pd.getTotalCount() != 4) {
                return false;
            }
            if (!pd.equals(new BasicDomain("id", 22, 111, (short) 1, (short) 4, 0.2, -12))) {
                return false;
            }
            final Domain a1 = new BasicDomain("a", 1, 10, (short) 1, (short) 4, 0.1, -12);
            final BasicDomain a1_copy = new BasicDomain("a", 1, 10, (short) 1, (short) 4, 0.1, -12);
            final BasicDomain a1_equal = new BasicDomain("a", 524, 743994, (short) 1, (short) 300, 3.0005, 230);
            final BasicDomain a2 = new BasicDomain("a", 1, 10, (short) 2, (short) 4, 0.1, -12);
            final BasicDomain a3 = new BasicDomain("A", 1, 10, (short) 1, (short) 4, 0.1, -12);
            if (!a1.equals(a1)) {
                return false;
            }
            if (!a1.equals(a1_copy)) {
                return false;
            }
            if (!a1.equals(a1_equal)) {
                return false;
            }
            if (!a1.equals(a2)) {
                return false;
            }
            if (a1.equals(a3)) {
                return false;
            }
            if (a1.compareTo(a1) != 0) {
                return false;
            }
            if (a1.compareTo(a1_copy) != 0) {
                return false;
            }
            if (a1.compareTo(a1_equal) != 0) {
                return false;
            }
            if (a1.compareTo(a2) != 0) {
                return false;
            }
            if (a1.compareTo(a3) == 0) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicNodeMethods() {
        try {
            if (PhylogenyNode.getNodeCount() != 0) {
                return false;
            }
            final PhylogenyNode n1 = new PhylogenyNode();
            final PhylogenyNode n2 = PhylogenyNode
                    .createInstanceFromNhxString("", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            final PhylogenyNode n3 = PhylogenyNode
                    .createInstanceFromNhxString("n3", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            final PhylogenyNode n4 = PhylogenyNode
                    .createInstanceFromNhxString("n4:0.01", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (n1.isHasAssignedEvent()) {
                return false;
            }
            if (PhylogenyNode.getNodeCount() != 4) {
                return false;
            }
            if (n3.getIndicator() != 0) {
                return false;
            }
            if (n3.getNumberOfExternalNodes() != 1) {
                return false;
            }
            if (!n3.isExternal()) {
                return false;
            }
            if (!n3.isRoot()) {
                return false;
            }
            if (!n4.getName().equals("n4")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testCommonPrefix() {
        final List<String> l0 = new ArrayList<>();
        l0.add("abc");
        if (!ForesterUtil.greatestCommonPrefix(l0).equals("abc")) {
            return false;
        }
        final List<String> l1 = new ArrayList<>();
        l1.add("abc");
        l1.add("abX");
        if (!ForesterUtil.greatestCommonPrefix(l1).equals("ab")) {
            return false;
        }
        final List<String> l2 = new ArrayList<>();
        l2.add("abc");
        l2.add("abX");
        l2.add("axy");
        if (!ForesterUtil.greatestCommonPrefix(l2).equals("a")) {
            return false;
        }
        final List<String> l3 = new ArrayList<>();
        l3.add("abXsdfsdfsdfsdfsdfsd");
        l3.add("abXsdfsdfsdfsdfsdfsd");
        l3.add("abc");
        l3.add("abXsdfsdfsdfsdfsdfsd");
        l3.add("ab");
        l3.add("abc");
        l3.add("ab");
        if (!ForesterUtil.greatestCommonPrefix(l3).equals("ab")) {
            return false;
        }
        final List<String> l4 = new ArrayList<>();
        l4.add("abXsdfsdfsdfsdfsdfsd");
        l4.add("abXsdfsdfsdfsdfsdfsd");
        l4.add("abc");
        l4.add("Xsdfsdfsdfsdfsdfsd");
        l4.add("ab");
        l4.add("abc");
        if (!ForesterUtil.greatestCommonPrefix(l4).equals("")) {
            return false;
        }
        final List<String> l5 = new ArrayList<>();
        l5.add("");
        if (!ForesterUtil.greatestCommonPrefix(l5).equals("")) {
            return false;
        }
        final List<String> l6 = new ArrayList<>();
        l6.add("abc");
        l6.add("abX");
        l6.add("");
        if (!ForesterUtil.greatestCommonPrefix(l6).equals("")) {
            return false;
        }
        return true;
    }

    private static boolean testCommonPrefixSep() {
        final List<String> l0 = new ArrayList<>();
        l0.add("a.b.c");
        if (!ForesterUtil.greatestCommonPrefix(l0, ".").equals("a.b.c")) {
            return false;
        }
        final List<String> l1 = new ArrayList<>();
        l1.add("a.b.c");
        l1.add("a.b.X");
        if (!ForesterUtil.greatestCommonPrefix(l1, ".").equals("a.b")) {
            return false;
        }
        final List<String> l2 = new ArrayList<>();
        l2.add("a.b.c.");
        l2.add("a.b.X.");
        l2.add("a.x.y.");
        if (!ForesterUtil.greatestCommonPrefix(l2, ".").equals("a")) {
            return false;
        }
        final List<String> l3 = new ArrayList<>();
        l3.add("a/b/X/s/d/f/s/d/f/s/d/f/s/d/f/s/d/f/s/d/");
        l3.add("a/b/X/s/d/f/s/d/f/s/d/f/s/d/f/s/d/f/s/d");
        l3.add("a/b/c");
        l3.add("a/b/X/s/d/f/s/d/f/s/d/f/s/d/f/s/d/f/s/d/");
        l3.add("a/b/");
        l3.add("a/b/c/");
        l3.add("a/b////////");
        if (!ForesterUtil.greatestCommonPrefix(l3, "/").equals("a/b")) {
            return false;
        }
        final List<String> l4 = new ArrayList<>();
        l4.add("a.b.X.s.d.f.s.d.f.s.d.f.s.d.f.s.d.f.s.d");
        l4.add("a.b.X.s.d.f.s.d.f.s.d.f.s.d.f.s.d.f.s.d");
        l4.add("a.b.c");
        l4.add("X.s.d.f.s.d.f.s.d.f.s.d.f.s.d.f.s.d...");
        l4.add("a.b");
        l4.add("a.b.c");
        if (!ForesterUtil.greatestCommonPrefix(l4, ".").equals("")) {
            return false;
        }
        final List<String> l5 = new ArrayList<>();
        l5.add("");
        if (!ForesterUtil.greatestCommonPrefix(l5, "_").equals("")) {
            return false;
        }
        final List<String> l6 = new ArrayList<>();
        l6.add("_");
        l6.add("__");
        if (!ForesterUtil.greatestCommonPrefix(l6, "_").equals("")) {
            return false;
        }
        final List<String> l7 = new ArrayList<>();
        l7.add("a,b,c");
        l7.add("a,b,X");
        l7.add("");
        l7.add(",,,,,,,,,,");
        if (!ForesterUtil.greatestCommonPrefix(l7, ",").equals("")) {
            return false;
        }
        final List<String> l8 = new ArrayList<>();
        l8.add("123.304.403.04");
        l8.add("123.304.403.04.02");
        l8.add("123.304.403.03.03");
        if (!ForesterUtil.greatestCommonPrefix(l8, ".").equals("123.304.403")) {
            return false;
        }
        final List<String> l9 = new ArrayList<>();
        l9.add("123.304.403.04");
        l9.add("123.304.403.04.02");
        l9.add("123.304.402.03.03");
        if (!ForesterUtil.greatestCommonPrefix(l9, ".").equals("123.304")) {
            return false;
        }
        final List<String> l10 = new ArrayList<>();
        l10.add("abcde");
        l10.add("adc");
        if (!ForesterUtil.greatestCommonPrefix(l10, ".").equals("")) {
            return false;
        }
        return true;
    }

    private static boolean testContainsPrefix() {
        if (!ForesterUtil.isContainsPrefix("a.b", "a", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix("a.b.c", "a", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix("a.b.c", "a.b", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix("a.b", "a.b", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix("a", "a", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix(".a.b", ".a", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix(".a.b.", ".a", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix(".a.b.", ".a.", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix("a..b.", "a", ".")) {
            return false;
        }
        if (!ForesterUtil.isContainsPrefix("a..b.", "a..", ".")) {
            return false;
        }
        if (ForesterUtil.isContainsPrefix("a", "a.b", ".")) {
            return false;
        }
        if (ForesterUtil.isContainsPrefix("a_b", "a", ".")) {
            return false;
        }
        if (ForesterUtil.isContainsPrefix(".a.", ".a.b.", ".")) {
            return false;
        }
        if (ForesterUtil.isContainsPrefix("a.b.c", "a.x", ".")) {
            return false;
        }
        return true;
    }

    private static boolean testUTF8ParsingFromFile() {
        try {
            final PhyloXmlParser xml_parser = PhyloXmlParser.createPhyloXmlParser();
            final Phylogeny[] phylogenies_xml = ParserBasedPhylogenyFactory.getInstance()
                    .create(new File(Test.PATH_TO_TEST_DATA + "chars.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_xml.length != 1) {
                return false;
            }
            final Phylogeny[] phylogenies_xml2 = ParserBasedPhylogenyFactory.getInstance()
                    .create(new StringBuffer(phylogenies_xml[0].toPhyloXML(0)), xml_parser);
            final Phylogeny[] phylogenies_nh = ParserBasedPhylogenyFactory.getInstance()
                    .create(new File(Test.PATH_TO_TEST_DATA + "chars.nh"), new NHXParser());
            if (phylogenies_nh.length != 1) {
                return false;
            }
            final Phylogeny[] phylogenies_nex = ParserBasedPhylogenyFactory.getInstance()
                    .create(new File(Test.PATH_TO_TEST_DATA + "chars.nex"), new NexusPhylogeniesParser());
            if (phylogenies_nex.length != 1) {
                return false;
            }
            final String[] xml_n = phylogenies_xml[0].getAllExternalNodeNames();
            final String[] xml_n2 = phylogenies_xml2[0].getAllExternalNodeNames();
            final String[] nh_n = phylogenies_nh[0].getAllExternalNodeNames();
            final String[] nex_n = phylogenies_nex[0].getAllExternalNodeNames();
            final String n0 = "AQ~!@#$%^&*()_+-=\\{}|;:\"<>?,./";
            final String n1 = "€‚ƒ„…†‡ˆ‰Š‹ŒŽ‘’“”•–—˜˜˜™š›œžŸ¡¢£¤¥¦§¨©ª«¬®¯°±¹²³´µ¶·¸º»¼¿À÷þÿ";
            final String n2 = "漢字ひらがなカタカナ";
            final String n3 = "อักษรไทย";
            final String n4 = "繁體字";
            final String n5 = "한글";
            final String n6 = "देवनागरी";
            final String n7 = "chữ Quốc ngữ";
            final String n8 = "ру́сский язы́к";
            final String n9 = "អក្សរខ្មែរ";
            if (!xml_n[0].equals(n0)) {
                System.out.println(xml_n[0]);
                System.out.println(n0);
                return false;
            }
            if (!xml_n2[0].equals(n0)) {
                System.out.println(xml_n2[0]);
                System.out.println(n0);
                return false;
            }
            if (!nh_n[0].equals(n0)) {
                System.out.println(nh_n[0]);
                System.out.println(n0);
                return false;
            }
            if (!nex_n[0].equals(n0)) {
                System.out.println(nex_n[0]);
                System.out.println(n0);
                return false;
            }
            if (!xml_n[1].equals(n1)) {
                System.out.println(xml_n[1]);
                System.out.println(n1);
                return false;
            }
            if (!xml_n2[1].equals(n1)) {
                System.out.println(xml_n2[1]);
                System.out.println(n1);
                return false;
            }
            if (!nh_n[1].equals(n1)) {
                System.out.println(nh_n[1]);
                System.out.println(n1);
                return false;
            }
            if (!nex_n[1].equals(n1)) {
                System.out.println(nex_n[1]);
                System.out.println(n1);
                return false;
            }
            if (!xml_n[2].equals(n2)) {
                System.out.println(xml_n[2]);
                System.out.println(n2);
                return false;
            }
            if (!xml_n2[2].equals(n2)) {
                System.out.println(xml_n2[2]);
                System.out.println(n2);
                return false;
            }
            if (!nh_n[2].equals(n2)) {
                System.out.println(nh_n[2]);
                System.out.println(n2);
                return false;
            }
            if (!nex_n[2].equals(n2)) {
                System.out.println(nex_n[2]);
                System.out.println(n2);
                return false;
            }
            //
            if (!xml_n[3].equals(n3)) {
                System.out.println(xml_n[3]);
                System.out.println(n3);
                return false;
            }
            if (!xml_n2[3].equals(n3)) {
                System.out.println(xml_n2[3]);
                System.out.println(n3);
                return false;
            }
            if (!nh_n[3].equals(n3)) {
                System.out.println(nh_n[3]);
                System.out.println(n3);
                return false;
            }
            if (!nex_n[3].equals(n3)) {
                System.out.println(nex_n[3]);
                System.out.println(n3);
                return false;
            }
            if (!xml_n[4].equals(n4)) {
                System.out.println(xml_n[4]);
                System.out.println(n4);
                return false;
            }
            if (!nh_n[4].equals(n4)) {
                System.out.println(nh_n[4]);
                System.out.println(n4);
                return false;
            }
            if (!nex_n[4].equals(n4)) {
                System.out.println(nex_n[4]);
                System.out.println(n4);
                return false;
            }
            if (!xml_n[5].equals(n5)) {
                System.out.println(xml_n[5]);
                System.out.println(n5);
                return false;
            }
            if (!nh_n[5].equals(n5)) {
                System.out.println(nh_n[5]);
                System.out.println(n5);
                return false;
            }
            if (!nex_n[5].equals(n5)) {
                System.out.println(nex_n[5]);
                System.out.println(n5);
                return false;
            }
            if (!xml_n[6].equals(n6)) {
                System.out.println(xml_n[6]);
                System.out.println(n6);
                return false;
            }
            if (!nh_n[6].equals(n6)) {
                System.out.println(nh_n[6]);
                System.out.println(n6);
                return false;
            }
            if (!nex_n[6].equals(n6)) {
                System.out.println(nex_n[6]);
                System.out.println(n6);
                return false;
            }
            if (!xml_n[7].equals(n7)) {
                System.out.println(xml_n[7]);
                System.out.println(n7);
                return false;
            }
            if (!nh_n[7].equals(n7)) {
                System.out.println(nh_n[7]);
                System.out.println(n7);
                return false;
            }
            if (!nex_n[7].equals(n7)) {
                System.out.println(nex_n[7]);
                System.out.println(n7);
                return false;
            }
            if (!xml_n[8].equals(n8)) {
                System.out.println(xml_n[8]);
                System.out.println(n8);
                return false;
            }
            if (!nh_n[8].equals(n8)) {
                System.out.println(nh_n[8]);
                System.out.println(n8);
                return false;
            }
            if (!nex_n[8].equals(n8)) {
                System.out.println(nex_n[8]);
                System.out.println(n8);
                return false;
            }
            if (!xml_n[9].equals(n9)) {
                System.out.println(xml_n[9]);
                System.out.println(n9);
                return false;
            }
            if (!xml_n2[9].equals(n9)) {
                System.out.println(xml_n2[9]);
                System.out.println(n9);
                return false;
            }
            if (!nh_n[9].equals(n9)) {
                System.out.println(nh_n[9]);
                System.out.println(n9);
                return false;
            }
            if (!nex_n[9].equals(n9)) {
                System.out.println(nex_n[9]);
                System.out.println(n9);
                return false;
            }
            if (!phylogenies_xml[0].toNewHampshire().equals(phylogenies_nh[0].toNewHampshire())) {
                System.out.println(phylogenies_xml[0].toNewHampshire());
                System.out.println(phylogenies_nh[0].toNewHampshire());
                return false;
            }
            if (!phylogenies_xml[0].toNewHampshire().equals(phylogenies_nex[0].toNewHampshire())) {
                System.out.println(phylogenies_xml[0].toNewHampshire());
                System.out.println(phylogenies_nex[0].toNewHampshire());
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicPhyloXMLparsing() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final PhyloXmlParser xml_parser = PhyloXmlParser.createPhyloXmlParser();
            final Phylogeny[] phylogenies_0 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_test_t1.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_0.length != 4) {
                return false;
            }
            final Phylogeny t1 = phylogenies_0[0];
            final Phylogeny t2 = phylogenies_0[1];
            final Phylogeny t3 = phylogenies_0[2];
            final Phylogeny t4 = phylogenies_0[3];
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            if (!t1.isRooted()) {
                return false;
            }
            if (t1.isRerootable()) {
                return false;
            }
            if (!t1.getType().equals("gene_tree")) {
                return false;
            }
            if (t2.getNumberOfExternalNodes() != 2) {
                return false;
            }
            if (!isEqual(t2.getNode("node a").getDistanceToParent(), 1.0)) {
                return false;
            }
            if (!isEqual(t2.getNode("node b").getDistanceToParent(), 2.0)) {
                return false;
            }
            if (t2.getNode("node a").getNodeData().getTaxonomies().size() != 2) {
                return false;
            }
            if (!t2.getNode("node a").getNodeData().getTaxonomy(0).getCommonName().equals("some parasite")) {
                return false;
            }
            if (!t2.getNode("node a").getNodeData().getTaxonomy(1).getCommonName().equals("the host")) {
                return false;
            }
            if (t2.getNode("node a").getNodeData().getSequences().size() != 2) {
                return false;
            }
            if (!t2.getNode("node a").getNodeData().getSequence(0).getMolecularSequence()
                    .startsWith("actgtgggggt")) {
                return false;
            }
            if (!t2.getNode("node a").getNodeData().getSequence(1).getMolecularSequence()
                    .startsWith("ctgtgatgcat")) {
                return false;
            }
            if (t3.getNumberOfExternalNodes() != 4) {
                return false;
            }
            if (!t1.getName().equals("t1")) {
                return false;
            }
            if (!t2.getName().equals("t2")) {
                return false;
            }
            if (!t3.getName().equals("t3")) {
                return false;
            }
            if (!t4.getName().equals("t4")) {
                return false;
            }
            if (!t3.getIdentifier().getValue().equals("1-1")) {
                return false;
            }
            if (!t3.getIdentifier().getProvider().equals("treebank")) {
                return false;
            }
            if (!t3.getNode("root node").isDuplication()) {
                return false;
            }
            if (!t3.getNode("node a").isDuplication()) {
                return false;
            }
            if (t3.getNode("node a").isSpeciation()) {
                return false;
            }
            if (t3.getNode("node bc").isDuplication()) {
                return false;
            }
            if (!t3.getNode("node bc").isSpeciation()) {
                return false;
            }
            if (!t3.getNode("root node").getNodeData().getSequence().getType().equals("protein")) {
                return false;
            }
            if (!t3.getNode("root node").getNodeData().getSequence().getName()
                    .equals("Apoptosis facilitator Bcl-2-like 14 protein")) {
                return false;
            }
            if (!t3.getNode("root node").getNodeData().getSequence().getSymbol().equals("BCL2L14")) {
                return false;
            }
            if (!t3.getNode("root node").getNodeData().getSequence().getAccession().getValue().equals("Q9BZR8")) {
                return false;
            }
            if (!t3.getNode("root node").getNodeData().getSequence().getAccession().getSource()
                    .equals("UniProtKB")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getDesc()
                    .equals("apoptosis")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getRef()
                    .equals("GO:0006915")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getSource()
                    .equals("UniProtKB")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getEvidence()
                    .equals("experimental")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getType()
                    .equals("function")) {
                return false;
            }
            if ((t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getConfidence()
                    .getValue() != 1) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getConfidence().getType()
                    .equals("ml")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getDesc()
                    .equals("apoptosis")) {
                return false;
            }
            if ((t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getAppliesTo() != AppliesTo.ANNOTATION) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getDataType().equals("xsd:double")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getRef().equals("AFFY:expression")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getUnit().equals("AFFY:x")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getValue().equals("0.2")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("MED:disease").get(0).getValue().equals("lymphoma")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(1)).getRef()
                    .equals("GO:0005829")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getAnnotation(0)).getDesc()
                    .equals("intracellular organelle")) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getUri(0).getType().equals("source"))) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getUri(0).getDescription()
                    .equals("UniProt link"))) {
                return false;
            }
            if (!(t3.getNode("root node").getNodeData().getSequence().getLocation().equals("12p13-p12"))) {
                return false;
            }
            final SortedSet<Accession> x = t3.getNode("root node").getNodeData().getSequence().getCrossReferences();
            if (x.size() != 4) {
                return false;
            }
            int c = 0;
            for (final Accession acc : x) {
                if (c == 0) {
                    if (!acc.getSource().equals("KEGG")) {
                        return false;
                    }
                    if (!acc.getValue().equals("hsa:596")) {
                        return false;
                    }
                }
                c++;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicPhyloXMLparsingRoundtrip() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final PhyloXmlParser xml_parser = PhyloXmlParser.createPhyloXmlParser();
            if (USE_LOCAL_PHYLOXML_SCHEMA) {
                xml_parser.setValidateAgainstSchema(PHYLOXML_LOCAL_XSD);
            } else {
                xml_parser.setValidateAgainstSchema(PHYLOXML_REMOTE_XSD);
            }
            final Phylogeny[] phylogenies_0 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_test_t1.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_0.length != 4) {
                return false;
            }
            final StringBuffer t1_sb = new StringBuffer(phylogenies_0[0].toPhyloXML(0));
            final Phylogeny[] phylogenies_t1 = factory.create(t1_sb, xml_parser);
            if (phylogenies_t1.length != 1) {
                return false;
            }
            final Phylogeny t1_rt = phylogenies_t1[0];
            if (!t1_rt.getDistanceUnit().equals("cc")) {
                return false;
            }
            if (!t1_rt.isRooted()) {
                return false;
            }
            if (t1_rt.isRerootable()) {
                return false;
            }
            if (!t1_rt.getType().equals("gene_tree")) {
                return false;
            }
            final StringBuffer t2_sb = new StringBuffer(phylogenies_0[1].toPhyloXML(0));
            final Phylogeny[] phylogenies_t2 = factory.create(t2_sb, xml_parser);
            final Phylogeny t2_rt = phylogenies_t2[0];
            if (t2_rt.getNode("node a").getNodeData().getTaxonomies().size() != 2) {
                return false;
            }
            if (!t2_rt.getNode("node a").getNodeData().getTaxonomy(0).getCommonName().equals("some parasite")) {
                return false;
            }
            if (!t2_rt.getNode("node a").getNodeData().getTaxonomy(1).getCommonName().equals("the host")) {
                return false;
            }
            if (t2_rt.getNode("node a").getNodeData().getSequences().size() != 2) {
                return false;
            }
            if (!t2_rt.getNode("node a").getNodeData().getSequence(0).getMolecularSequence()
                    .startsWith("actgtgggggt")) {
                return false;
            }
            if (!t2_rt.getNode("node a").getNodeData().getSequence(1).getMolecularSequence()
                    .startsWith("ctgtgatgcat")) {
                return false;
            }
            final StringBuffer t3_sb_0 = new StringBuffer(phylogenies_0[2].toPhyloXML(0));
            final Phylogeny[] phylogenies_1_0 = factory.create(t3_sb_0, xml_parser);
            final StringBuffer t3_sb = new StringBuffer(phylogenies_1_0[0].toPhyloXML(0));
            final Phylogeny[] phylogenies_1 = factory.create(t3_sb, xml_parser);
            if (phylogenies_1.length != 1) {
                return false;
            }
            final Phylogeny t3_rt = phylogenies_1[0];
            if (!t3_rt.getName().equals("t3")) {
                return false;
            }
            if (t3_rt.getNumberOfExternalNodes() != 4) {
                return false;
            }
            if (!t3_rt.getIdentifier().getValue().equals("1-1")) {
                return false;
            }
            if (!t3_rt.getIdentifier().getProvider().equals("treebank")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getSequence().getType().equals("protein")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getSequence().getName()
                    .equals("Apoptosis facilitator Bcl-2-like 14 protein")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getSequence().getSymbol().equals("BCL2L14")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getSequence().getAccession().getValue()
                    .equals("Q9BZR8")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getSequence().getAccession().getSource()
                    .equals("UniProtKB")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getDesc()
                    .equals("apoptosis")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getRef()
                    .equals("GO:0006915")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getSource()
                    .equals("UniProtKB")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getEvidence()
                    .equals("experimental")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getType()
                    .equals("function")) {
                return false;
            }
            if ((t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getConfidence()
                    .getValue() != 1) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getConfidence()
                    .getType().equals("ml")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getDesc()
                    .equals("apoptosis")) {
                return false;
            }
            if ((t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getAppliesTo() != AppliesTo.ANNOTATION) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getDataType().equals("xsd:double")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getRef().equals("AFFY:expression")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getUnit().equals("AFFY:x")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("AFFY:expression").get(0).getValue().equals("0.2")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(2)).getProperties()
                    .getProperties("MED:disease").get(0).getValue().equals("lymphoma")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(1)).getRef()
                    .equals("GO:0005829")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getAnnotation(0)).getDesc()
                    .equals("intracellular organelle")) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getUri(0).getType()
                    .equals("source"))) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getUri(0).getDescription()
                    .equals("UniProt link"))) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getSequence().getLocation().equals("12p13-p12"))) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getReference().getDoi()
                    .equals("10.1038/387489a0"))) {
                return false;
            }
            if (!(t3_rt.getNode("root node").getNodeData().getReference().getDescription()
                    .equals("Aguinaldo, A. M. A.; J. M. Turbeville, L. S. Linford, M. C. Rivera, J. R. Garey, R. A. Raff, & J. A. Lake (1997). \"Evidence for a clade of nematodes, arthropods and other moulting animals\". Nature 387 (6632): 489–493."))) {
                System.out.println(t3_rt.getNode("root node").getNodeData().getReference().getDescription());
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getTaxonomy().getTaxonomyCode().equals("ECDYS")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getTaxonomy().getScientificName().equals("ecdysozoa")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getTaxonomy().getCommonName()
                    .equals("molting animals")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getTaxonomy().getIdentifier().getValue().equals("1")) {
                return false;
            }
            if (!t3_rt.getNode("root node").getNodeData().getTaxonomy().getIdentifier().getProvider()
                    .equals("ncbi")) {
                return false;
            }
            if (t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture()
                    .getTotalLength() != 124) {
                return false;
            }
            if (!t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture().getDomain(0)
                    .getName().equals("B")) {
                return false;
            }
            if (t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture().getDomain(0)
                    .getFrom() != 21) {
                return false;
            }
            if (t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture().getDomain(0)
                    .getTo() != 44) {
                return false;
            }
            if (t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture().getDomain(0)
                    .getLength() != 24) {
                return false;
            }
            if (t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture().getDomain(0)
                    .getConfidence() != 0) {
                return false;
            }
            if (!t3_rt.getNode("node bc").getNodeData().getSequence().getDomainArchitecture().getDomain(0).getId()
                    .equals("pfam")) {
                return false;
            }
            if (t3_rt.getNode("node bb").getNodeData().getBinaryCharacters().getGainedCharacters().size() != 3) {
                return false;
            }
            if (t3_rt.getNode("node bb").getNodeData().getBinaryCharacters().getPresentCharacters().size() != 2) {
                return false;
            }
            if (t3_rt.getNode("node bb").getNodeData().getBinaryCharacters().getLostCharacters().size() != 1) {
                return false;
            }
            if (!t3_rt.getNode("node bb").getNodeData().getBinaryCharacters().getType().equals("domains")) {
                return false;
            }
            final Taxonomy taxbb = t3_rt.getNode("node bb").getNodeData().getTaxonomy();
            if (!taxbb.getAuthority().equals("Stephenson, 1935")) {
                return false;
            }
            if (!taxbb.getCommonName().equals("starlet sea anemone")) {
                return false;
            }
            if (!taxbb.getIdentifier().getProvider().equals("EOL")) {
                return false;
            }
            if (!taxbb.getIdentifier().getValue().equals("704294")) {
                return false;
            }
            if (!taxbb.getTaxonomyCode().equals("NEMVE")) {
                return false;
            }
            if (!taxbb.getScientificName().equals("Nematostella vectensis")) {
                return false;
            }
            if (taxbb.getSynonyms().size() != 2) {
                return false;
            }
            if (!taxbb.getSynonyms().contains("Nematostella vectensis Stephenson1935")) {
                return false;
            }
            if (!taxbb.getSynonyms().contains("See Anemone")) {
                return false;
            }
            if (!taxbb.getUri(0).getDescription().equals("EOL")) {
                return false;
            }
            if (!taxbb.getUri(0).getType().equals("linkout")) {
                return false;
            }
            if (!taxbb.getUri(0).getValue().toString().equals("http://www.eol.org/pages/704294")) {
                return false;
            }
            if (((BinaryCharacters) t3_rt.getNode("node bb").getNodeData().getBinaryCharacters().copy())
                    .getLostCount() != BinaryCharacters.COUNT_DEFAULT) {
                return false;
            }
            if (t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getGainedCount() != 1) {
                return false;
            }
            if (t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getGainedCharacters().size() != 1) {
                return false;
            }
            if (t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getLostCount() != 3) {
                return false;
            }
            if (t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getLostCharacters().size() != 3) {
                return false;
            }
            if (t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getPresentCount() != 2) {
                return false;
            }
            if (t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getPresentCharacters().size() != 2) {
                return false;
            }
            if (!t3_rt.getNode("node b").getNodeData().getBinaryCharacters().getType().equals("characters")) {
                return false;
            }
            if (!t3_rt.getNode("node ba").getNodeData().getDate().getDesc().equals("Silurian")) {
                return false;
            }
            if (!t3_rt.getNode("node ba").getNodeData().getDate().getValue().toPlainString()
                    .equalsIgnoreCase("435")) {
                return false;
            }
            if (!t3_rt.getNode("node ba").getNodeData().getDate().getMin().toPlainString()
                    .equalsIgnoreCase("416")) {
                return false;
            }
            if (!t3_rt.getNode("node ba").getNodeData().getDate().getMax().toPlainString()
                    .equalsIgnoreCase("443.7")) {
                return false;
            }
            if (!t3_rt.getNode("node ba").getNodeData().getDate().getUnit().equals("mya")) {
                return false;
            }
            if (!t3_rt.getNode("node bb").getNodeData().getDate().getDesc().equals("Triassic")) {
                return false;
            }
            if (!t3_rt.getNode("node bc").getNodeData().getDate().getValue().toPlainString()
                    .equalsIgnoreCase("433")) {
                return false;
            }
            final SortedSet<Accession> x = t3_rt.getNode("root node").getNodeData().getSequence()
                    .getCrossReferences();
            if (x.size() != 4) {
                return false;
            }
            int c = 0;
            for (final Accession acc : x) {
                if (c == 0) {
                    if (!acc.getSource().equals("KEGG")) {
                        return false;
                    }
                    if (!acc.getValue().equals("hsa:596")) {
                        return false;
                    }
                }
                c++;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicPhyloXMLparsingValidating() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            PhyloXmlParser xml_parser = null;
            try {
                xml_parser = PhyloXmlParser.createPhyloXmlParserXsdValidating();
            } catch (final Exception e) {
                // Do nothing -- means were not running from jar.
            }
            if (xml_parser == null) {
                xml_parser = PhyloXmlParser.createPhyloXmlParser();
                if (USE_LOCAL_PHYLOXML_SCHEMA) {
                    xml_parser.setValidateAgainstSchema(PHYLOXML_LOCAL_XSD);
                } else {
                    xml_parser.setValidateAgainstSchema(PHYLOXML_REMOTE_XSD);
                }
            }
            final Phylogeny[] phylogenies_0 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_test_t1.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_0.length != 4) {
                return false;
            }
            final Phylogeny t1 = phylogenies_0[0];
            final Phylogeny t2 = phylogenies_0[1];
            final Phylogeny t3 = phylogenies_0[2];
            final Phylogeny t4 = phylogenies_0[3];
            if (!t1.getName().equals("t1")) {
                return false;
            }
            if (!t2.getName().equals("t2")) {
                return false;
            }
            if (!t3.getName().equals("t3")) {
                return false;
            }
            if (!t4.getName().equals("t4")) {
                return false;
            }
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            if (t2.getNumberOfExternalNodes() != 2) {
                return false;
            }
            if (t3.getNumberOfExternalNodes() != 4) {
                return false;
            }
            final String x2 = Test.PATH_TO_TEST_DATA + "phyloxml_test_t1.xml";
            final Phylogeny[] phylogenies_1 = factory.create(new File(x2), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println("errors:");
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_1.length != 4) {
                return false;
            }
            final Phylogeny[] phylogenies_2 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_test_t3.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println("errors:");
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_2.length != 1) {
                return false;
            }
            if (phylogenies_2[0].getNumberOfExternalNodes() != 2) {
                return false;
            }
            final Phylogeny[] phylogenies_3 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_test_t4.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_3.length != 2) {
                return false;
            }
            final Phylogeny a = phylogenies_3[0];
            if (!a.getName().equals("tree 4")) {
                return false;
            }
            if (a.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!a.getNode("node b1").getNodeData().getSequence().getName().equals("b1 gene")) {
                return false;
            }
            if (!a.getNode("node b1").getNodeData().getTaxonomy().getCommonName().equals("b1 species")) {
                return false;
            }
            final Phylogeny[] phylogenies_4 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "special_characters.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_4.length != 1) {
                return false;
            }
            final Phylogeny s = phylogenies_4[0];
            if (s.getNumberOfExternalNodes() != 6) {
                return false;
            }
            s.getNode("first");
            s.getNode("<>");
            s.getNode("\"<a'b&c'd\">\"");
            s.getNode("'''\"");
            s.getNode("\"\"\"");
            s.getNode("dick & doof");
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPhyloXMLparsingValidating() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            PhyloXmlParser xml_parser = null;
            try {
                xml_parser = PhyloXmlParser.createPhyloXmlParserXsdValidating();
            } catch (final Exception e) {
                // Do nothing -- means were not running from jar.
            }
            if (xml_parser == null) {
                xml_parser = PhyloXmlParser.createPhyloXmlParser();
                if (USE_LOCAL_PHYLOXML_SCHEMA) {
                    xml_parser.setValidateAgainstSchema(PHYLOXML_LOCAL_XSD);
                } else {
                    xml_parser.setValidateAgainstSchema(PHYLOXML_REMOTE_XSD);
                }
            }
            final Phylogeny[] phylogenies_0 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_test_1.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_0.length != 3) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicProtein() {
        try {
            final BasicProtein p0 = new BasicProtein("p0", "owl", 0);
            final Domain a = new BasicDomain("a", 1, 10, (short) 1, (short) 5, 0.1, -12);
            final Domain b = new BasicDomain("b", 11, 20, (short) 1, (short) 5, 0.1, -12);
            final Domain c = new BasicDomain("c", 9, 23, (short) 1, (short) 5, 0.1, -12);
            final Domain d = new BasicDomain("d", 15, 30, (short) 1, (short) 5, 0.1, -12);
            final Domain e = new BasicDomain("e", 60, 70, (short) 1, (short) 5, 0.1, -12);
            final Domain x = new BasicDomain("x", 100, 110, (short) 1, (short) 5, 0.1, -12);
            final Domain y = new BasicDomain("y", 100, 110, (short) 1, (short) 5, 0.1, -12);
            p0.addProteinDomain(y);
            p0.addProteinDomain(e);
            p0.addProteinDomain(b);
            p0.addProteinDomain(c);
            p0.addProteinDomain(d);
            p0.addProteinDomain(a);
            p0.addProteinDomain(x);
            if (!p0.toDomainArchitectureString("~").equals("a~b~c~d~e~x~y")) {
                return false;
            }
            if (!p0.toDomainArchitectureString("~", 3, "=").equals("a~b~c~d~e~x~y")) {
                return false;
            }
            final BasicProtein aa0 = new BasicProtein("aa", "owl", 0);
            final Domain a1 = new BasicDomain("a", 1, 10, (short) 1, (short) 5, 0.1, -12);
            aa0.addProteinDomain(a1);
            if (!aa0.toDomainArchitectureString("~").equals("a")) {
                return false;
            }
            if (!aa0.toDomainArchitectureString("~", 3, "").equals("a")) {
                return false;
            }
            final BasicProtein aa1 = new BasicProtein("aa", "owl", 0);
            final Domain a11 = new BasicDomain("a", 1, 10, (short) 1, (short) 5, 0.1, -12);
            final Domain a12 = new BasicDomain("a", 2, 20, (short) 1, (short) 5, 0.1, -12);
            aa1.addProteinDomain(a11);
            aa1.addProteinDomain(a12);
            if (!aa1.toDomainArchitectureString("~").equals("a~a")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 3, "").equals("a~a")) {
                return false;
            }
            aa1.addProteinDomain(new BasicDomain("a", 20, 30, (short) 1, (short) 5, 0.1, -12));
            if (!aa1.toDomainArchitectureString("~").equals("a~a~a")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 3, "").equals("aaa")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 4, "").equals("a~a~a")) {
                return false;
            }
            aa1.addProteinDomain(new BasicDomain("a", 30, 40, (short) 1, (short) 5, 0.1, -12));
            if (!aa1.toDomainArchitectureString("~").equals("a~a~a~a")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 3, "").equals("aaa")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 4, "").equals("aaa")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 5, "").equals("a~a~a~a")) {
                return false;
            }
            aa1.addProteinDomain(new BasicDomain("b", 32, 40, (short) 1, (short) 5, 0.1, -12));
            if (!aa1.toDomainArchitectureString("~").equals("a~a~a~a~b")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 3, "").equals("aaa~b")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 4, "").equals("aaa~b")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 5, "").equals("a~a~a~a~b")) {
                return false;
            }
            aa1.addProteinDomain(new BasicDomain("c", 1, 2, (short) 1, (short) 5, 0.1, -12));
            if (!aa1.toDomainArchitectureString("~").equals("c~a~a~a~a~b")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 3, "").equals("c~aaa~b")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 4, "").equals("c~aaa~b")) {
                return false;
            }
            if (!aa1.toDomainArchitectureString("~", 5, "").equals("c~a~a~a~a~b")) {
                return false;
            }
            final BasicProtein p00 = new BasicProtein("p0", "owl", 0);
            final Domain a0 = new BasicDomain("a", 1, 10, (short) 1, (short) 5, 0.1, -12);
            final Domain b0 = new BasicDomain("b", 11, 20, (short) 1, (short) 5, 0.1, -12);
            final Domain c0 = new BasicDomain("c", 9, 23, (short) 1, (short) 5, 0.1, -12);
            final Domain d0 = new BasicDomain("d", 15, 30, (short) 1, (short) 5, 0.1, -12);
            final Domain e0 = new BasicDomain("e", 60, 70, (short) 1, (short) 5, 0.1, -12);
            final Domain e1 = new BasicDomain("e", 61, 71, (short) 1, (short) 5, 0.1, -12);
            final Domain e2 = new BasicDomain("e", 62, 72, (short) 1, (short) 5, 0.1, -12);
            final Domain e3 = new BasicDomain("e", 63, 73, (short) 1, (short) 5, 0.1, -12);
            final Domain e4 = new BasicDomain("e", 64, 74, (short) 1, (short) 5, 0.1, -12);
            final Domain e5 = new BasicDomain("e", 65, 75, (short) 1, (short) 5, 0.1, -12);
            final Domain x0 = new BasicDomain("x", 100, 110, (short) 1, (short) 5, 0.1, -12);
            final Domain y0 = new BasicDomain("y", 100, 110, (short) 1, (short) 5, 0.1, -12);
            final Domain y1 = new BasicDomain("y", 120, 130, (short) 1, (short) 5, 0.1, -12);
            final Domain y2 = new BasicDomain("y", 140, 150, (short) 1, (short) 5, 0.1, -12);
            final Domain y3 = new BasicDomain("y", 160, 170, (short) 1, (short) 5, 0.1, -12);
            final Domain z0 = new BasicDomain("z", 200, 210, (short) 1, (short) 5, 0.1, -12);
            final Domain z1 = new BasicDomain("z", 300, 310, (short) 1, (short) 5, 0.1, -12);
            final Domain z2 = new BasicDomain("z", 400, 410, (short) 1, (short) 5, 0.1, -12);
            final Domain zz0 = new BasicDomain("Z", 500, 510, (short) 1, (short) 5, 0.1, -12);
            final Domain zz1 = new BasicDomain("Z", 600, 610, (short) 1, (short) 5, 0.1, -12);
            p00.addProteinDomain(y0);
            p00.addProteinDomain(e0);
            p00.addProteinDomain(b0);
            p00.addProteinDomain(c0);
            p00.addProteinDomain(d0);
            p00.addProteinDomain(a0);
            p00.addProteinDomain(x0);
            p00.addProteinDomain(y1);
            p00.addProteinDomain(y2);
            p00.addProteinDomain(y3);
            p00.addProteinDomain(e1);
            p00.addProteinDomain(e2);
            p00.addProteinDomain(e3);
            p00.addProteinDomain(e4);
            p00.addProteinDomain(e5);
            p00.addProteinDomain(z0);
            p00.addProteinDomain(z1);
            p00.addProteinDomain(z2);
            p00.addProteinDomain(zz0);
            p00.addProteinDomain(zz1);
            if (!p00.toDomainArchitectureString("~", 3, "").equals("a~b~c~d~eee~x~yyy~zzz~Z~Z")) {
                return false;
            }
            if (!p00.toDomainArchitectureString("~", 4, "").equals("a~b~c~d~eee~x~yyy~z~z~z~Z~Z")) {
                return false;
            }
            if (!p00.toDomainArchitectureString("~", 5, "").equals("a~b~c~d~eee~x~y~y~y~y~z~z~z~Z~Z")) {
                return false;
            }
            if (!p00.toDomainArchitectureString("~", 6, "").equals("a~b~c~d~eee~x~y~y~y~y~z~z~z~Z~Z")) {
                return false;
            }
            if (!p00.toDomainArchitectureString("~", 7, "").equals("a~b~c~d~e~e~e~e~e~e~x~y~y~y~y~z~z~z~Z~Z")) {
                return false;
            }
            // A0  A10  B15  A20  B25  A30  B35  B40  C50  A60  C70  D80
            final Domain A0 = new BasicDomain("A", 0, 25, (short) 1, (short) 4, 0.1, -12);
            final Domain A10 = new BasicDomain("A", 10, 11, (short) 1, (short) 4, 0.1, -12);
            final Domain B15 = new BasicDomain("B", 11, 16, (short) 1, (short) 4, 0.1, -12);
            final Domain A20 = new BasicDomain("A", 20, 100, (short) 1, (short) 4, 0.1, -12);
            final Domain B25 = new BasicDomain("B", 25, 26, (short) 1, (short) 4, 0.1, -12);
            final Domain A30 = new BasicDomain("A", 30, 31, (short) 1, (short) 4, 0.1, -12);
            final Domain B35 = new BasicDomain("B", 31, 40, (short) 1, (short) 4, 0.1, -12);
            final Domain B40 = new BasicDomain("B", 40, 600, (short) 1, (short) 4, 0.1, -12);
            final Domain C50 = new BasicDomain("C", 50, 59, (short) 1, (short) 4, 0.1, -12);
            final Domain A60 = new BasicDomain("A", 60, 395, (short) 1, (short) 4, 0.1, -12);
            final Domain C70 = new BasicDomain("C", 70, 71, (short) 1, (short) 4, 0.1, -12);
            final Domain D80 = new BasicDomain("D", 80, 81, (short) 1, (short) 4, 0.1, -12);
            final BasicProtein p = new BasicProtein("p", "owl", 0);
            p.addProteinDomain(B15);
            p.addProteinDomain(C50);
            p.addProteinDomain(A60);
            p.addProteinDomain(A30);
            p.addProteinDomain(C70);
            p.addProteinDomain(B35);
            p.addProteinDomain(B40);
            p.addProteinDomain(A0);
            p.addProteinDomain(A10);
            p.addProteinDomain(A20);
            p.addProteinDomain(B25);
            p.addProteinDomain(D80);
            List<String> domains_ids = new ArrayList<>();
            domains_ids.add("A");
            domains_ids.add("B");
            domains_ids.add("C");
            if (!p.contains(domains_ids, false)) {
                return false;
            }
            if (!p.contains(domains_ids, true)) {
                return false;
            }
            domains_ids.add("X");
            if (p.contains(domains_ids, false)) {
                return false;
            }
            if (p.contains(domains_ids, true)) {
                return false;
            }
            domains_ids = new ArrayList<>();
            domains_ids.add("A");
            domains_ids.add("C");
            domains_ids.add("D");
            if (!p.contains(domains_ids, false)) {
                return false;
            }
            if (!p.contains(domains_ids, true)) {
                return false;
            }
            domains_ids = new ArrayList<>();
            domains_ids.add("A");
            domains_ids.add("D");
            domains_ids.add("C");
            if (!p.contains(domains_ids, false)) {
                return false;
            }
            if (p.contains(domains_ids, true)) {
                return false;
            }
            domains_ids = new ArrayList<>();
            domains_ids.add("A");
            domains_ids.add("A");
            domains_ids.add("B");
            if (!p.contains(domains_ids, false)) {
                return false;
            }
            if (!p.contains(domains_ids, true)) {
                return false;
            }
            domains_ids = new ArrayList<>();
            domains_ids.add("A");
            domains_ids.add("A");
            domains_ids.add("A");
            domains_ids.add("B");
            domains_ids.add("B");
            if (!p.contains(domains_ids, false)) {
                return false;
            }
            if (!p.contains(domains_ids, true)) {
                return false;
            }
            domains_ids = new ArrayList<>();
            domains_ids.add("A");
            domains_ids.add("A");
            domains_ids.add("B");
            domains_ids.add("A");
            domains_ids.add("B");
            domains_ids.add("B");
            domains_ids.add("A");
            domains_ids.add("B");
            domains_ids.add("C");
            domains_ids.add("A");
            domains_ids.add("C");
            domains_ids.add("D");
            if (!p.contains(domains_ids, false)) {
                return false;
            }
            if (p.contains(domains_ids, true)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicTable() {
        try {
            final BasicTable<String> t0 = new BasicTable<>();
            if (t0.getNumberOfColumns() != 0) {
                return false;
            }
            if (t0.getNumberOfRows() != 0) {
                return false;
            }
            t0.setValue(3, 2, "23");
            t0.setValue(10, 1, "error");
            t0.setValue(10, 1, "110");
            t0.setValue(9, 1, "19");
            t0.setValue(1, 10, "101");
            t0.setValue(10, 10, "1010");
            t0.setValue(100, 10, "10100");
            t0.setValue(0, 0, "00");
            if (!t0.getValue(3, 2).equals("23")) {
                return false;
            }
            if (!t0.getValue(10, 1).equals("110")) {
                return false;
            }
            if (!t0.getValueAsString(1, 10).equals("101")) {
                return false;
            }
            if (!t0.getValueAsString(10, 10).equals("1010")) {
                return false;
            }
            if (!t0.getValueAsString(100, 10).equals("10100")) {
                return false;
            }
            if (!t0.getValueAsString(9, 1).equals("19")) {
                return false;
            }
            if (!t0.getValueAsString(0, 0).equals("00")) {
                return false;
            }
            if (t0.getNumberOfColumns() != 101) {
                return false;
            }
            if (t0.getNumberOfRows() != 11) {
                return false;
            }
            if (t0.getValueAsString(49, 4) != null) {
                return false;
            }
            final String l = ForesterUtil.getLineSeparator();
            final StringBuffer source = new StringBuffer();
            source.append("" + l);
            source.append("# 1 1 1 1 1 1 1 1" + l);
            source.append(" 00 01 02 03" + l);
            source.append("   10 11 12 13  " + l);
            source.append("20 21 22 23 " + l);
            source.append("    30  31    32 33" + l);
            source.append("40 41 42 43" + l);
            source.append("  # 1 1 1 1 1 " + l);
            source.append("50 51 52 53 54" + l);
            final BasicTable<String> t1 = BasicTableParser.parse(source.toString(), ' ');
            // A space delimiter collapses runs of spaces (whitespace-aligned columns),
            // so this space-delimited table has no empty columns. Other delimiters
            // (e.g. the ';' tables below) keep empty fields, hence their higher column
            // counts and shifted cell positions.
            if (t1.getNumberOfColumns() != 5) {
                return false;
            }
            if (t1.getNumberOfRows() != 6) {
                return false;
            }
            if (!t1.getValueAsString(0, 0).equals("00")) {
                return false;
            }
            if (!t1.getValueAsString(1, 0).equals("01")) {
                return false;
            }
            if (!t1.getValueAsString(3, 0).equals("03")) {
                return false;
            }
            if (!t1.getValueAsString(4, 5).equals("54")) {
                return false;
            }
            final StringBuffer source1 = new StringBuffer();
            source1.append("" + l);
            source1.append("# 1; 1; 1; 1 ;1 ;1; 1 ;1;" + l);
            source1.append(" 00; 01 ;02;03" + l);
            source1.append("   10; 11; 12; 13  " + l);
            source1.append("20; 21; 22; 23 " + l);
            source1.append("    30;  31;    32; 33" + l);
            source1.append("40;41;42;43" + l);
            source1.append("  # 1 1 1 1 1 " + l);
            source1.append(";;;50  ;  ;52; 53;;54   " + l);
            final BasicTable<String> t2 = BasicTableParser.parse(source1.toString(), ';');
            if (t2.getNumberOfColumns() != 9) {
                return false;
            }
            if (t2.getNumberOfRows() != 6) {
                return false;
            }
            if (!t2.getValueAsString(0, 0).equals("00")) {
                return false;
            }
            if (!t2.getValueAsString(1, 0).equals("01")) {
                return false;
            }
            if (!t2.getValueAsString(3, 0).equals("03")) {
                return false;
            }
            if (!t2.getValueAsString(3, 3).equals("33")) {
                return false;
            }
            if (!t2.getValueAsString(6, 5).equals("53")) {
                return false;
            }
            if (!t2.getValueAsString(1, 5).equals("")) {
                return false;
            }
            final StringBuffer source2 = new StringBuffer();
            source2.append("" + l);
            source2.append("comment: 1; 1; 1; 1 ;1 ;1; 1 ;1;" + l);
            source2.append(" 00; 01 ;02;03" + l);
            source2.append("   10; 11; 12; 13  " + l);
            source2.append("20; 21; 22; 23 " + l);
            source2.append("                     " + l);
            source2.append("    30;  31;    32; 33" + l);
            source2.append("40;41;42;43" + l);
            source2.append("  comment: 1 1 1 1 1 " + l);
            source2.append(";;;50  ;   52; 53;;54   " + l);
            final List<BasicTable<String>> tl = BasicTableParser
                    .parse(source2.toString(), ';', false, false, "comment:", false);
            if (tl.size() != 2) {
                return false;
            }
            final BasicTable<String> t3 = tl.get(0);
            final BasicTable<String> t4 = tl.get(1);
            if (t3.getNumberOfColumns() != 4) {
                return false;
            }
            if (t3.getNumberOfRows() != 3) {
                return false;
            }
            if (t4.getNumberOfColumns() != 8) {
                return false;
            }
            if (t4.getNumberOfRows() != 3) {
                return false;
            }
            if (!t3.getValueAsString(0, 0).equals("00")) {
                return false;
            }
            if (!t4.getValueAsString(0, 0).equals("30")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicTolXMLparsing() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final TolParser parser = new TolParser();
            final Phylogeny[] phylogenies_0 = factory.create(Test.PATH_TO_TEST_DATA + "tol_2484.tol", parser);
            if (parser.getErrorCount() > 0) {
                System.out.println(parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_0.length != 1) {
                return false;
            }
            final Phylogeny t1 = phylogenies_0[0];
            if (t1.getNumberOfExternalNodes() != 5) {
                return false;
            }
            if (!t1.isRooted()) {
                return false;
            }
            if (!t1.getRoot().getNodeData().getTaxonomy().getScientificName().equals("Mesozoa")) {
                return false;
            }
            if (!t1.getRoot().getNodeData().getTaxonomy().getIdentifier().getValue().equals("2484")) {
                return false;
            }
            if (!t1.getRoot().getChildNode(0).getNodeData().getTaxonomy().getScientificName()
                    .equals("Rhombozoa")) {
                return false;
            }
            if (t1.getRoot().getChildNode(0).getNumberOfDescendants() != 3) {
                return false;
            }
            final Phylogeny[] phylogenies_1 = factory.create(Test.PATH_TO_TEST_DATA + "tol_2.tol", parser);
            if (parser.getErrorCount() > 0) {
                System.out.println(parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_1.length != 1) {
                return false;
            }
            final Phylogeny t2 = phylogenies_1[0];
            if (t2.getNumberOfExternalNodes() != 664) {
                return false;
            }
            if (!t2.isRooted()) {
                return false;
            }
            if (!t2.getRoot().getNodeData().getTaxonomy().getScientificName().equals("Eubacteria")) {
                return false;
            }
            if (!t2.getRoot().getNodeData().getTaxonomy().getIdentifier().getValue().equals("2")) {
                return false;
            }
            if (t2.getRoot().getNumberOfDescendants() != 24) {
                return false;
            }
            if (t2.getRoot().getNumberOfDescendants() != 24) {
                return false;
            }
            if (!t2.getRoot().getChildNode(0).getNodeData().getTaxonomy().getScientificName()
                    .equals("Aquificae")) {
                return false;
            }
            if (!t2.getRoot().getChildNode(0).getChildNode(0).getNodeData().getTaxonomy().getScientificName()
                    .equals("Aquifex")) {
                return false;
            }
            final Phylogeny[] phylogenies_2 = factory.create(Test.PATH_TO_TEST_DATA + "tol_5.tol", parser);
            if (parser.getErrorCount() > 0) {
                System.out.println(parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_2.length != 1) {
                return false;
            }
            final Phylogeny t3 = phylogenies_2[0];
            if (t3.getNumberOfExternalNodes() != 184) {
                return false;
            }
            if (!t3.getRoot().getNodeData().getTaxonomy().getScientificName().equals("Viruses")) {
                return false;
            }
            if (!t3.getRoot().getNodeData().getTaxonomy().getIdentifier().getValue().equals("5")) {
                return false;
            }
            if (t3.getRoot().getNumberOfDescendants() != 6) {
                return false;
            }
            final Phylogeny[] phylogenies_3 = factory.create(Test.PATH_TO_TEST_DATA + "tol_4567.tol", parser);
            if (parser.getErrorCount() > 0) {
                System.out.println(parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_3.length != 1) {
                return false;
            }
            final Phylogeny t4 = phylogenies_3[0];
            if (t4.getNumberOfExternalNodes() != 1) {
                return false;
            }
            if (!t4.getRoot().getNodeData().getTaxonomy().getScientificName().equals("Marpissa decorata")) {
                return false;
            }
            if (!t4.getRoot().getNodeData().getTaxonomy().getIdentifier().getValue().equals("4567")) {
                return false;
            }
            if (t4.getRoot().getNumberOfDescendants() != 0) {
                return false;
            }
            final Phylogeny[] phylogenies_4 = factory.create(Test.PATH_TO_TEST_DATA + "tol_16299.tol", parser);
            if (parser.getErrorCount() > 0) {
                System.out.println(parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_4.length != 1) {
                return false;
            }
            final Phylogeny t5 = phylogenies_4[0];
            if (t5.getNumberOfExternalNodes() != 13) {
                return false;
            }
            if (!t5.getRoot().getNodeData().getTaxonomy().getScientificName().equals("Hominidae")) {
                return false;
            }
            if (!t5.getRoot().getNodeData().getTaxonomy().getIdentifier().getValue().equals("16299")) {
                return false;
            }
            if (t5.getRoot().getNumberOfDescendants() != 2) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testBasicTreeMethods() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t2 = factory.create("((A:1,B:2)AB:1,(C:3,D:5)CD:3)ABCD:0.5", new NHXParser())[0];
            if (t2.getNumberOfExternalNodes() != 4) {
                return false;
            }
            if (t2.calculateHeight(false) != 8.5) {
                System.out.println(t2.calculateHeight(false));
                return false;
            }
            if (!t2.isCompletelyBinary()) {
                return false;
            }
            if (t2.isEmpty()) {
                return false;
            }
            final Phylogeny t3 = factory.create("((A:1,B:2,C:10)ABC:1,(D:3,E:5)DE:3)", new NHXParser())[0];
            if (t3.getNumberOfExternalNodes() != 5) {
                return false;
            }
            if (t3.calculateHeight(true) != 11) {
                return false;
            }
            if (t3.isCompletelyBinary()) {
                return false;
            }
            final PhylogenyNode n = t3.getNode("ABC");
            final Phylogeny t4 = factory.create("((A:1,B:2,C:10)ABC:1,(D:3,E:5)DE:3,(F,G,H,I))",
                    new NHXParser())[0];
            if (t4.getNumberOfExternalNodes() != 9) {
                return false;
            }
            if (t4.calculateHeight(false) != 11) {
                return false;
            }
            if (t4.isCompletelyBinary()) {
                return false;
            }
            final StringBuffer sb5 = new StringBuffer("(((A11:2)A1:2,(A21:1,A22:2,A23)A2:11,A3:2)A:2,B:10,C:3,D:8)");
            final Phylogeny t5 = factory.create(sb5.toString(), new NHXParser())[0];
            if (t5.getNumberOfExternalNodes() != 8) {
                return false;
            }
            if (t5.calculateHeight(false) != 15) {
                return false;
            }
            final StringBuffer sb6 = new StringBuffer("(X,Y,Z,(((A111)A11:2)A1:2,(X,Y,Z,A21:1,A22:2,A23)A2:11,A3:2)A:2,B:10,C:3,D:8)");
            final Phylogeny t6 = factory.create(sb6.toString(), new NHXParser())[0];
            if (t6.calculateHeight(true) != 15) {
                return false;
            }
            final StringBuffer sb7 = new StringBuffer("(((A11:2)A1:2,(A21:1,A22:2,A23)A2:11,A3:2)A:2,B:10,C:15,D:8)");
            final Phylogeny t7 = factory.create(sb7.toString(), new NHXParser())[0];
            if (t7.calculateHeight(true) != 15) {
                return false;
            }
            final StringBuffer sb8 = new StringBuffer("(((A11:11)A1:2,(A21:2,A22:2,A23,A24,AA:)A2:11,A3:2)A:2,B:15,C:15,D:15)");
            final Phylogeny t8 = factory.create(sb8.toString(), new NHXParser())[0];
            if (t8.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (t8.calculateHeight(true) != 15) {
                return false;
            }
            final char[] a9 = new char[]{'a'};
            final Phylogeny t9 = factory.create(a9, new NHXParser())[0];
            if (t9.calculateHeight(true) != 0) {
                return false;
            }
            final char[] a10 = new char[]{'a', ':', '6'};
            final Phylogeny t10 = factory.create(a10, new NHXParser())[0];
            if (t10.calculateHeight(true) != 6) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testConfidenceAssessor() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((((A,B)ab,C)abc,D)abcd,E)abcde", new NHXParser())[0];
            final Phylogeny[] ev0 = factory
                    .create("((((A,B),C),D),E);((((A,B),C),D),E);((((A,B),C),D),E);((((A,B),C),D),E);",
                            new NHXParser());
            ConfidenceAssessor.evaluate("bootstrap", ev0, t0, false, 1, 0, 2);
            if (!isEqual(t0.getNode("ab").getBranchData().getConfidence(0).getValue(), 3)) {
                return false;
            }
            if (!isEqual(t0.getNode("abc").getBranchData().getConfidence(0).getValue(), 3)) {
                return false;
            }
            final Phylogeny t1 = factory.create("((((A,B)ab[&&NHX:B=50],C)abc,D)abcd,E)abcde", new NHXParser())[0];
            final Phylogeny[] ev1 = factory
                    .create("((((A,B),C),D),E);((A,B),((E,D),C));(((A,B),C),(E,D));(A,(((E,D),C),B));(B,(A,((E,D),C)));(C,((E,D),(A,B)));(D,(E,((A,B),C)));",
                            new NHXParser());
            ConfidenceAssessor.evaluate("bootstrap", ev1, t1, false, 1);
            if (!isEqual(t1.getNode("ab").getBranchData().getConfidence(1).getValue(), 7)) {
                return false;
            }
            if (!isEqual(t1.getNode("abc").getBranchData().getConfidence(0).getValue(), 7)) {
                return false;
            }
            final Phylogeny t_b = factory.create("((((A,C)ac,D)acd,E)acde,B)abcde", new NHXParser())[0];
            final Phylogeny[] ev_b = factory
                    .create("((A,C),X);((A,X),C);(A,C);((((A,B),C),D),E);((A,B),((E,D),C));(((A,B),C),(E,D));(A,(((E,D),C),B));(B,(A,((E,D),C)));(C,((E,D),(A,B)));(D,(E,((A,B),C)));((((A,C)ac,D)acd,E)acde,B)abcd",
                            new NHXParser());
            ConfidenceAssessor.evaluate("bootstrap", ev_b, t_b, false, 1);
            if (!isEqual(t_b.getNode("ac").getBranchData().getConfidence(0).getValue(), 4)) {
                return false;
            }
            if (!isEqual(t_b.getNode("acd").getBranchData().getConfidence(0).getValue(), 1)) {
                return false;
            }
            //
            final Phylogeny t1x = factory.create("((((A,B)ab,C)abc,D)abcd,E)abcde", new NHXParser())[0];
            final Phylogeny[] ev1x = factory
                    .create("((((A,B),C),D),E);((A,B),((E,D),C));(((A,B),C),(E,D));(A,(((E,D),C),B));(B,(A,((E,D),C)));(C,((E,D),(A,B)));(D,(E,((A,B),C)));",
                            new NHXParser());
            ConfidenceAssessor.evaluate("bootstrap", ev1x, t1x, true, 1);
            if (!isEqual(t1x.getNode("ab").getBranchData().getConfidence(0).getValue(), 7)) {
                return false;
            }
            if (!isEqual(t1x.getNode("abc").getBranchData().getConfidence(0).getValue(), 7)) {
                return false;
            }
            final Phylogeny t_bx = factory.create("((((A,C)ac,D)acd,E)acde,B)abcde", new NHXParser())[0];
            final Phylogeny[] ev_bx = factory
                    .create("((((A,B),C),D),E);((A,B),((E,D),C));(((A,B),C),(E,D));(A,(((E,D),C),B));(B,(A,((E,D),C)));(C,((E,D),(A,B)));(D,(E,((A,B),C)));((((A,C)ac,D)acd,E)acde,B)abcd",
                            new NHXParser());
            ConfidenceAssessor.evaluate("bootstrap", ev_bx, t_bx, true, 1);
            if (!isEqual(t_bx.getNode("ac").getBranchData().getConfidence(0).getValue(), 1)) {
                return false;
            }
            if (!isEqual(t_bx.getNode("acd").getBranchData().getConfidence(0).getValue(), 1)) {
                return false;
            }
            final Phylogeny[] t2 = factory
                    .create("((((a,b),c),d),e);(((a,b),c),(d,e));(((((a,b),c),d),e),f);((((a,b),c),(d,e)),f);(((a,b),c),d,e);((a,b,c),d,e);",
                            new NHXParser());
            final Phylogeny[] ev2 = factory
                    .create("((((a,b),c),d),e);((((a,b),c),d),e);((((a,b),e),d),c);((((a,b),e),d),c);(((a,b),(c,d)),e);((a,b),x);((a,b),(x,y));(a,b);(a,e);(a,b,c);",
                            new NHXParser());
            for (final Phylogeny target : t2) {
                ConfidenceAssessor.evaluate("bootstrap", ev2, target, false, 1);
            }
            final Phylogeny t4 = factory.create("((((((A,B)ab,C)abc,D)abcd,E)abcde,F)abcdef,G)abcdefg",
                    new NHXParser())[0];
            final Phylogeny[] ev4 = factory.create("(((A,B),C),(X,Y));((F,G),((A,B,C),(D,E)))", new NHXParser());
            ConfidenceAssessor.evaluate("bootstrap", ev4, t4, false, 1);
            if (!isEqual(t4.getNode("ab").getBranchData().getConfidence(0).getValue(), 1)) {
                return false;
            }
            if (!isEqual(t4.getNode("abc").getBranchData().getConfidence(0).getValue(), 2)) {
                return false;
            }
            if (!isEqual(t4.getNode("abcde").getBranchData().getConfidence(0).getValue(), 1)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testCopyOfNodeData() {
        try {
            final PhylogenyNode n1 = PhylogenyNode
                    .createInstanceFromNhxString("n5:0.1[&&NHX:S=Ecoli:E=1.1.1.1:D=Y:Co=Y:B=56:T=1:O=22:SO=33:SN=44:W=2:C=10.20.30:XN=S=tag1=value1=unit1]");
            final PhylogenyNode n2 = n1.copyNodeData();
            if (!n1.toNewHampshireX().equals(n2.toNewHampshireX())) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testCreateBalancedPhylogeny() {
        try {
            final Phylogeny p0 = DevelopmentTools.createBalancedPhylogeny(6, 5);
            if (p0.getRoot().getNumberOfDescendants() != 5) {
                return false;
            }
            if (p0.getNumberOfExternalNodes() != 15625) {
                return false;
            }
            final Phylogeny p1 = DevelopmentTools.createBalancedPhylogeny(2, 10);
            if (p1.getRoot().getNumberOfDescendants() != 10) {
                return false;
            }
            if (p1.getNumberOfExternalNodes() != 100) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testCreateUriForSeqWeb() {
        try {
            final PhylogenyNode n = new PhylogenyNode();
            n.setName("tr|B3RJ64");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.UNIPROT_KB + "B3RJ64")) {
                return false;
            }
            n.setName("B0LM41_HUMAN");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null)
                    .equals(ForesterUtil.UNIPROT_KB + "B0LM41_HUMAN")) {
                return false;
            }
            n.setName("NP_001025424");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null)
                    .equals(ForesterUtil.NCBI_PROTEIN + "NP_001025424")) {
                return false;
            }
            n.setName("_NM_001030253-");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null)
                    .equals(ForesterUtil.NCBI_NUCCORE + "NM_001030253")) {
                return false;
            }
            n.setName("XM_002122186");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null)
                    .equals(ForesterUtil.NCBI_NUCCORE + "XM_002122186")) {
                return false;
            }
            n.setName("dgh_AAA34956_gdg");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.NCBI_PROTEIN + "AAA34956")) {
                return false;
            }
            n.setName("AAA34956");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.NCBI_PROTEIN + "AAA34956")) {
                return false;
            }
            n.setName("GI:394892");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.NCBI_GI + "394892")) {
                System.out.println(TreePanelUtil.createUriForSeqWeb(n, null, null));
                return false;
            }
            n.setName("gi_394892");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.NCBI_GI + "394892")) {
                System.out.println(TreePanelUtil.createUriForSeqWeb(n, null, null));
                return false;
            }
            n.setName("gi6335_gi_394892_56635_Gi_43");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.NCBI_GI + "394892")) {
                System.out.println(TreePanelUtil.createUriForSeqWeb(n, null, null));
                return false;
            }
            n.setName("P12345");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.UNIPROT_KB + "P12345")) {
                System.out.println(TreePanelUtil.createUriForSeqWeb(n, null, null));
                return false;
            }
            n.setName("gi_fdgjmn-3jk5-243 mnefmn fg023-0 P12345 4395jtmnsrg02345m1ggi92450jrg890j4t0j240");
            if (!TreePanelUtil.createUriForSeqWeb(n, null, null).equals(ForesterUtil.UNIPROT_KB + "P12345")) {
                System.out.println(TreePanelUtil.createUriForSeqWeb(n, null, null));
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testDataObjects() {
        try {
            final Confidence s0 = new Confidence();
            final Confidence s1 = new Confidence();
            if (!s0.isEqual(s1)) {
                return false;
            }
            final Confidence s2 = new Confidence(0.23, "bootstrap");
            final Confidence s3 = new Confidence(0.23, "bootstrap");
            if (s2.isEqual(s1)) {
                return false;
            }
            if (!s2.isEqual(s3)) {
                return false;
            }
            final Confidence s4 = (Confidence) s3.copy();
            if (!s4.isEqual(s3)) {
                return false;
            }
            s3.asSimpleText();
            s3.asText();
            // Taxonomy
            // ----------
            final Taxonomy t1 = new Taxonomy();
            final Taxonomy t2 = new Taxonomy();
            final Taxonomy t3 = new Taxonomy();
            final Taxonomy t4 = new Taxonomy();
            final Taxonomy t5 = new Taxonomy();
            t1.setIdentifier(new Identifier("ecoli"));
            t1.setTaxonomyCode("ECOLI");
            t1.setScientificName("E. coli");
            t1.setCommonName("coli");
            final Taxonomy t0 = (Taxonomy) t1.copy();
            if (!t1.isEqual(t0)) {
                return false;
            }
            t2.setIdentifier(new Identifier("ecoli"));
            t2.setTaxonomyCode("OTHER");
            t2.setScientificName("what");
            t2.setCommonName("something");
            if (!t1.isEqual(t2)) {
                return false;
            }
            t2.setIdentifier(new Identifier("nemve"));
            if (t1.isEqual(t2)) {
                return false;
            }
            t1.setIdentifier(null);
            t3.setTaxonomyCode("ECOLI");
            t3.setScientificName("what");
            t3.setCommonName("something");
            if (!t1.isEqual(t3)) {
                return false;
            }
            t1.setIdentifier(null);
            t1.setTaxonomyCode("");
            t4.setScientificName("E. ColI");
            t4.setCommonName("something");
            if (!t1.isEqual(t4)) {
                return false;
            }
            t4.setScientificName("B. subtilis");
            t4.setCommonName("something");
            if (t1.isEqual(t4)) {
                return false;
            }
            t1.setIdentifier(null);
            t1.setTaxonomyCode("");
            t1.setScientificName("");
            t5.setCommonName("COLI");
            if (!t1.isEqual(t5)) {
                return false;
            }
            t5.setCommonName("vibrio");
            if (t1.isEqual(t5)) {
                return false;
            }
            // Identifier
            // ----------
            final Identifier id0 = new Identifier("123", "pfam");
            final Identifier id1 = (Identifier) id0.copy();
            if (!id1.isEqual(id1)) {
                return false;
            }
            if (!id1.isEqual(id0)) {
                return false;
            }
            if (!id0.isEqual(id1)) {
                return false;
            }
            id1.asSimpleText();
            id1.asText();
            // ProteinDomain
            // ---------------
            final ProteinDomain pd0 = new ProteinDomain("abc", 100, 200);
            final ProteinDomain pd1 = (ProteinDomain) pd0.copy();
            if (!pd1.isEqual(pd1)) {
                return false;
            }
            if (!pd1.isEqual(pd0)) {
                return false;
            }
            pd1.asSimpleText();
            pd1.asText();
            final ProteinDomain pd2 = new ProteinDomain(pd0.getName(), pd0.getFrom(), pd0.getTo(), "id");
            final ProteinDomain pd3 = (ProteinDomain) pd2.copy();
            if (!pd3.isEqual(pd3)) {
                return false;
            }
            if (!pd2.isEqual(pd3)) {
                return false;
            }
            if (!pd0.isEqual(pd3)) {
                return false;
            }
            pd3.asSimpleText();
            pd3.asText();
            // DomainArchitecture
            // ------------------
            final ProteinDomain d0 = new ProteinDomain("domain0", 10, 20);
            final ProteinDomain d1 = new ProteinDomain("domain1", 30, 40);
            final ProteinDomain d2 = new ProteinDomain("domain2", 50, 60);
            final ProteinDomain d3 = new ProteinDomain("domain3", 70, 80);
            final ProteinDomain d4 = new ProteinDomain("domain4", 90, 100);
            final ArrayList<PhylogenyData> domains0 = new ArrayList<>();
            domains0.add(d2);
            domains0.add(d0);
            domains0.add(d3);
            domains0.add(d1);
            final DomainArchitecture ds0 = new DomainArchitecture(domains0, 110);
            if (ds0.getNumberOfDomains() != 4) {
                return false;
            }
            final DomainArchitecture ds1 = (DomainArchitecture) ds0.copy();
            if (!ds0.isEqual(ds0)) {
                return false;
            }
            if (!ds0.isEqual(ds1)) {
                return false;
            }
            if (ds1.getNumberOfDomains() != 4) {
                return false;
            }
            final ArrayList<PhylogenyData> domains1 = new ArrayList<>();
            domains1.add(d1);
            domains1.add(d2);
            domains1.add(d4);
            domains1.add(d0);
            final DomainArchitecture ds2 = new DomainArchitecture(domains1, 200);
            if (ds0.isEqual(ds2)) {
                return false;
            }
            ds1.asSimpleText();
            ds1.asText();
            ds1.toNHX();
            final DomainArchitecture ds3 = new DomainArchitecture("120>30>40>0.9>b>50>60>0.4>c>10>20>0.1>a");
            if (!ds3.toNHX().toString().equals(":DS=120>10>20>0.1>a>30>40>0.9>b>50>60>0.4>c")) {
                System.out.println(ds3.toNHX());
                return false;
            }
            if (ds3.getNumberOfDomains() != 3) {
                return false;
            }
            // Event
            // -----
            final Event e1 = new Event(Event.EventType.fusion);
            if (e1.isDuplication()) {
                return false;
            }
            if (!e1.isFusion()) {
                return false;
            }
            if (!e1.asText().toString().equals("fusion")) {
                return false;
            }
            if (!e1.asSimpleText().toString().equals("fusion")) {
                return false;
            }
            final Event e11 = new Event(Event.EventType.fusion);
            if (!e11.isEqual(e1)) {
                return false;
            }
            if (!e11.toNHX().toString().equals("")) {
                return false;
            }
            final Event e2 = new Event(Event.EventType.speciation_or_duplication);
            if (e2.isDuplication()) {
                return false;
            }
            if (!e2.isSpeciationOrDuplication()) {
                return false;
            }
            if (!e2.asText().toString().equals("speciation_or_duplication")) {
                return false;
            }
            if (!e2.asSimpleText().toString().equals("?")) {
                return false;
            }
            if (!e2.toNHX().toString().equals(":D=?")) {
                return false;
            }
            if (e11.isEqual(e2)) {
                return false;
            }
            final Event e2c = (Event) e2.copy();
            if (!e2c.isEqual(e2)) {
                return false;
            }
            Event e3 = new Event(1, 2, 3);
            if (e3.isDuplication()) {
                return false;
            }
            if (e3.isSpeciation()) {
                return false;
            }
            if (e3.isGeneLoss()) {
                return false;
            }
            if (!e3.asText().toString().equals("duplications [1] speciations [2] gene-losses [3]")) {
                return false;
            }
            final Event e3c = (Event) e3.copy();
            final Event e3cc = (Event) e3c.copy();
            if (!e3c.asSimpleText().toString().equals("D2S3L")) {
                return false;
            }
            e3 = null;
            if (!e3c.isEqual(e3cc)) {
                return false;
            }
            Event e4 = new Event(1, 2, 3);
            if (!e4.asText().toString().equals("duplications [1] speciations [2] gene-losses [3]")) {
                return false;
            }
            if (!e4.asSimpleText().toString().equals("D2S3L")) {
                return false;
            }
            final Event e4c = (Event) e4.copy();
            e4 = null;
            final Event e4cc = (Event) e4c.copy();
            if (!e4cc.asText().toString().equals("duplications [1] speciations [2] gene-losses [3]")) {
                return false;
            }
            if (!e4c.isEqual(e4cc)) {
                return false;
            }
            final Event e5 = new Event();
            if (!e5.isUnassigned()) {
                return false;
            }
            if (!e5.asText().toString().equals("unassigned")) {
                return false;
            }
            if (!e5.asSimpleText().toString().equals("")) {
                return false;
            }
            final Event e6 = new Event(1, 0, 0);
            if (!e6.asText().toString().equals("duplication")) {
                return false;
            }
            if (!e6.asSimpleText().toString().equals("D")) {
                return false;
            }
            final Event e7 = new Event(0, 1, 0);
            if (!e7.asText().toString().equals("speciation")) {
                return false;
            }
            if (!e7.asSimpleText().toString().equals("S")) {
                return false;
            }
            final Event e8 = new Event(0, 0, 1);
            if (!e8.asText().toString().equals("gene-loss")) {
                return false;
            }
            if (!e8.asSimpleText().toString().equals("L")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testDeletionOfExternalNodes() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("A", new NHXParser())[0];
            final PhylogenyWriter w = new PhylogenyWriter();
            if (t0.isEmpty()) {
                return false;
            }
            if (t0.getNumberOfExternalNodes() != 1) {
                return false;
            }
            t0.deleteSubtree(t0.getNode("A"), false);
            if (t0.getNumberOfExternalNodes() != 0) {
                return false;
            }
            if (!t0.isEmpty()) {
                return false;
            }
            final Phylogeny t1 = factory.create("(A,B)r", new NHXParser())[0];
            if (t1.getNumberOfExternalNodes() != 2) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("A"), false);
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            if (!t1.getNode("B").getName().equals("B")) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("B"), false);
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("r"), false);
            if (!t1.isEmpty()) {
                return false;
            }
            final Phylogeny t2 = factory.create("((A,B),C)", new NHXParser())[0];
            if (t2.getNumberOfExternalNodes() != 3) {
                return false;
            }
            t2.deleteSubtree(t2.getNode("B"), false);
            if (t2.getNumberOfExternalNodes() != 2) {
                return false;
            }
            t2.toNewHampshireX();
            PhylogenyNode n = t2.getNode("A");
            if (!n.getNextExternalNode().getName().equals("C")) {
                return false;
            }
            t2.deleteSubtree(t2.getNode("A"), false);
            if (t2.getNumberOfExternalNodes() != 2) {
                return false;
            }
            t2.deleteSubtree(t2.getNode("C"), true);
            if (t2.getNumberOfExternalNodes() != 1) {
                return false;
            }
            final Phylogeny t3 = factory.create("((A,B),(C,D))", new NHXParser())[0];
            if (t3.getNumberOfExternalNodes() != 4) {
                return false;
            }
            t3.deleteSubtree(t3.getNode("B"), true);
            if (t3.getNumberOfExternalNodes() != 3) {
                return false;
            }
            n = t3.getNode("A");
            if (!n.getNextExternalNode().getName().equals("C")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getNextExternalNode().getName().equals("D")) {
                return false;
            }
            t3.deleteSubtree(t3.getNode("A"), true);
            if (t3.getNumberOfExternalNodes() != 2) {
                return false;
            }
            n = t3.getNode("C");
            if (!n.getNextExternalNode().getName().equals("D")) {
                return false;
            }
            t3.deleteSubtree(t3.getNode("C"), true);
            if (t3.getNumberOfExternalNodes() != 1) {
                return false;
            }
            t3.deleteSubtree(t3.getNode("D"), true);
            if (t3.getNumberOfExternalNodes() != 0) {
                return false;
            }
            final Phylogeny t4 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            if (t4.getNumberOfExternalNodes() != 6) {
                return false;
            }
            t4.deleteSubtree(t4.getNode("B2"), true);
            if (t4.getNumberOfExternalNodes() != 5) {
                return false;
            }
            String s = w.toNewHampshire(t4, true).toString();
            if (!s.equals("((A,(B11,B12)),(C,D));")) {
                return false;
            }
            t4.deleteSubtree(t4.getNode("B11"), true);
            if (t4.getNumberOfExternalNodes() != 4) {
                return false;
            }
            t4.deleteSubtree(t4.getNode("C"), true);
            if (t4.getNumberOfExternalNodes() != 3) {
                return false;
            }
            n = t4.getNode("A");
            n = n.getNextExternalNode();
            if (!n.getName().equals("B12")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("D")) {
                return false;
            }
            s = w.toNewHampshire(t4, true).toString();
            if (!s.equals("((A,B12),D);")) {
                return false;
            }
            final Phylogeny t5 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            t5.deleteSubtree(t5.getNode("A"), true);
            if (t5.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t5, true).toString();
            if (!s.equals("(((B11,B12),B2),(C,D));")) {
                return false;
            }
            final Phylogeny t6 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            t6.deleteSubtree(t6.getNode("B11"), true);
            if (t6.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t6, false).toString();
            if (!s.equals("((A,(B12,B2)),(C,D));")) {
                return false;
            }
            final Phylogeny t7 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            t7.deleteSubtree(t7.getNode("B12"), true);
            if (t7.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t7, true).toString();
            if (!s.equals("((A,(B11,B2)),(C,D));")) {
                return false;
            }
            final Phylogeny t8 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            t8.deleteSubtree(t8.getNode("B2"), true);
            if (t8.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t8, false).toString();
            if (!s.equals("((A,(B11,B12)),(C,D));")) {
                return false;
            }
            final Phylogeny t9 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            t9.deleteSubtree(t9.getNode("C"), true);
            if (t9.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t9, true).toString();
            if (!s.equals("((A,((B11,B12),B2)),D);")) {
                return false;
            }
            final Phylogeny t10 = factory.create("((A,((B11,B12),B2)),(C,D))", new NHXParser())[0];
            t10.deleteSubtree(t10.getNode("D"), true);
            if (t10.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t10, true).toString();
            if (!s.equals("((A,((B11,B12),B2)),C);")) {
                return false;
            }
            final Phylogeny t11 = factory.create("(A,B,C)", new NHXParser())[0];
            t11.deleteSubtree(t11.getNode("A"), true);
            if (t11.getNumberOfExternalNodes() != 2) {
                return false;
            }
            s = w.toNewHampshire(t11, true).toString();
            if (!s.equals("(B,C);")) {
                return false;
            }
            t11.deleteSubtree(t11.getNode("C"), true);
            if (t11.getNumberOfExternalNodes() != 1) {
                return false;
            }
            s = w.toNewHampshire(t11, false).toString();
            if (!s.equals("B;")) {
                return false;
            }
            final Phylogeny t12 = factory.create("((A1,A2,A3),(B1,B2,B3),(C1,C2,C3))", new NHXParser())[0];
            t12.deleteSubtree(t12.getNode("B2"), true);
            if (t12.getNumberOfExternalNodes() != 8) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("((A1,A2,A3),(B1,B3),(C1,C2,C3));")) {
                return false;
            }
            t12.deleteSubtree(t12.getNode("B3"), true);
            if (t12.getNumberOfExternalNodes() != 7) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("((A1,A2,A3),B1,(C1,C2,C3));")) {
                return false;
            }
            t12.deleteSubtree(t12.getNode("C3"), true);
            if (t12.getNumberOfExternalNodes() != 6) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("((A1,A2,A3),B1,(C1,C2));")) {
                return false;
            }
            t12.deleteSubtree(t12.getNode("A1"), true);
            if (t12.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("((A2,A3),B1,(C1,C2));")) {
                return false;
            }
            t12.deleteSubtree(t12.getNode("B1"), true);
            if (t12.getNumberOfExternalNodes() != 4) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("((A2,A3),(C1,C2));")) {
                return false;
            }
            t12.deleteSubtree(t12.getNode("A3"), true);
            if (t12.getNumberOfExternalNodes() != 3) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("(A2,(C1,C2));")) {
                return false;
            }
            t12.deleteSubtree(t12.getNode("A2"), true);
            if (t12.getNumberOfExternalNodes() != 2) {
                return false;
            }
            s = w.toNewHampshire(t12, true).toString();
            if (!s.equals("(C1,C2);")) {
                return false;
            }
            final Phylogeny t13 = factory.create("(A,B,C,(D:1.0,E:2.0):3.0)", new NHXParser())[0];
            t13.deleteSubtree(t13.getNode("D"), true);
            if (t13.getNumberOfExternalNodes() != 4) {
                return false;
            }
            s = w.toNewHampshire(t13, true).toString();
            if (!s.equals("(A,B,C,E:5.0);")) {
                return false;
            }
            final Phylogeny t14 = factory.create("((A,B,C,(D:0.1,E:0.4):1.0),F)", new NHXParser())[0];
            t14.deleteSubtree(t14.getNode("E"), true);
            if (t14.getNumberOfExternalNodes() != 5) {
                return false;
            }
            s = w.toNewHampshire(t14, true).toString();
            if (!s.equals("((A,B,C,D:1.1),F);")) {
                return false;
            }
            final Phylogeny t15 = factory.create("((A1,A2,A3,A4),(B1,B2,B3,B4),(C1,C2,C3,C4))", new NHXParser())[0];
            t15.deleteSubtree(t15.getNode("B2"), true);
            if (t15.getNumberOfExternalNodes() != 11) {
                return false;
            }
            t15.deleteSubtree(t15.getNode("B1"), true);
            if (t15.getNumberOfExternalNodes() != 10) {
                return false;
            }
            t15.deleteSubtree(t15.getNode("B3"), true);
            if (t15.getNumberOfExternalNodes() != 9) {
                return false;
            }
            t15.deleteSubtree(t15.getNode("B4"), true);
            if (t15.getNumberOfExternalNodes() != 8) {
                return false;
            }
            t15.deleteSubtree(t15.getNode("A1"), true);
            if (t15.getNumberOfExternalNodes() != 7) {
                return false;
            }
            t15.deleteSubtree(t15.getNode("C4"), true);
            if (t15.getNumberOfExternalNodes() != 6) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testDescriptiveStatistics() {
        try {
            final DescriptiveStatistics dss1 = new BasicDescriptiveStatistics();
            dss1.addValue(82);
            dss1.addValue(78);
            dss1.addValue(70);
            dss1.addValue(58);
            dss1.addValue(42);
            if (dss1.getN() != 5) {
                return false;
            }
            if (!Test.isEqual(dss1.getMin(), 42)) {
                return false;
            }
            if (!Test.isEqual(dss1.getMax(), 82)) {
                return false;
            }
            if (!Test.isEqual(dss1.arithmeticMean(), 66)) {
                return false;
            }
            if (!Test.isEqual(dss1.sampleStandardDeviation(), 16.24807680927192)) {
                return false;
            }
            if (!Test.isEqual(dss1.median(), 70)) {
                return false;
            }
            if (!Test.isEqual(dss1.midrange(), 62)) {
                return false;
            }
            if (!Test.isEqual(dss1.sampleVariance(), 264)) {
                return false;
            }
            if (!Test.isEqual(dss1.pearsonianSkewness(), -0.7385489458759964)) {
                return false;
            }
            if (!Test.isEqual(dss1.coefficientOfVariation(), 0.24618298195866547)) {
                return false;
            }
            if (!Test.isEqual(dss1.sampleStandardUnit(66 - 16.24807680927192), -1.0)) {
                return false;
            }
            if (!Test.isEqual(dss1.getValue(1), 78)) {
                return false;
            }
            dss1.addValue(123);
            if (!Test.isEqual(dss1.arithmeticMean(), 75.5)) {
                return false;
            }
            if (!Test.isEqual(dss1.getMax(), 123)) {
                return false;
            }
            if (!Test.isEqual(dss1.standardErrorOfMean(), 11.200446419674531)) {
                return false;
            }
            final DescriptiveStatistics dss2 = new BasicDescriptiveStatistics();
            dss2.addValue(-1.85);
            dss2.addValue(57.5);
            dss2.addValue(92.78);
            dss2.addValue(57.78);
            if (!Test.isEqual(dss2.median(), 57.64)) {
                return false;
            }
            if (!Test.isEqual(dss2.sampleStandardDeviation(), 39.266984753946495)) {
                return false;
            }
            final double[] a = dss2.getDataAsDoubleArray();
            if (!Test.isEqual(a[3], 57.78)) {
                return false;
            }
            dss2.addValue(-100);
            if (!Test.isEqual(dss2.sampleStandardDeviation(), 75.829111296388)) {
                return false;
            }
            if (!Test.isEqual(dss2.sampleVariance(), 5750.05412)) {
                return false;
            }
            final double[] ds = new double[14];
            ds[0] = 34;
            ds[1] = 23;
            ds[2] = 1;
            ds[3] = 32;
            ds[4] = 11;
            ds[5] = 2;
            ds[6] = 12;
            ds[7] = 33;
            ds[8] = 13;
            ds[9] = 22;
            ds[10] = 21;
            ds[11] = 35;
            ds[12] = 24;
            ds[13] = 31;
            final int[] bins = BasicDescriptiveStatistics.performBinning(ds, 0, 40, 4);
            if (bins.length != 4) {
                return false;
            }
            if (bins[0] != 2) {
                return false;
            }
            if (bins[1] != 3) {
                return false;
            }
            if (bins[2] != 4) {
                return false;
            }
            if (bins[3] != 5) {
                return false;
            }
            final double[] ds1 = new double[9];
            ds1[0] = 10.0;
            ds1[1] = 19.0;
            ds1[2] = 9.999;
            ds1[3] = 0.0;
            ds1[4] = 39.9;
            ds1[5] = 39.999;
            ds1[6] = 30.0;
            ds1[7] = 19.999;
            ds1[8] = 30.1;
            final int[] bins1 = BasicDescriptiveStatistics.performBinning(ds1, 0, 40, 4);
            if (bins1.length != 4) {
                return false;
            }
            if (bins1[0] != 2) {
                return false;
            }
            if (bins1[1] != 3) {
                return false;
            }
            if (bins1[2] != 0) {
                return false;
            }
            if (bins1[3] != 4) {
                return false;
            }
            final int[] bins1_1 = BasicDescriptiveStatistics.performBinning(ds1, 0, 40, 3);
            if (bins1_1.length != 3) {
                return false;
            }
            if (bins1_1[0] != 3) {
                return false;
            }
            if (bins1_1[1] != 2) {
                return false;
            }
            if (bins1_1[2] != 4) {
                return false;
            }
            final int[] bins1_2 = BasicDescriptiveStatistics.performBinning(ds1, 1, 39, 3);
            if (bins1_2.length != 3) {
                return false;
            }
            if (bins1_2[0] != 2) {
                return false;
            }
            if (bins1_2[1] != 2) {
                return false;
            }
            if (bins1_2[2] != 2) {
                return false;
            }
            final DescriptiveStatistics dss3 = new BasicDescriptiveStatistics();
            dss3.addValue(1);
            dss3.addValue(1);
            dss3.addValue(1);
            dss3.addValue(2);
            dss3.addValue(3);
            dss3.addValue(4);
            dss3.addValue(5);
            dss3.addValue(5);
            dss3.addValue(5);
            dss3.addValue(6);
            dss3.addValue(7);
            dss3.addValue(8);
            dss3.addValue(9);
            dss3.addValue(10);
            dss3.addValue(10);
            dss3.addValue(10);
            final AsciiHistogram histo = new AsciiHistogram(dss3);
            histo.toStringBuffer(10, '=', 40, 5);
            histo.toStringBuffer(3, 8, 10, '=', 40, 5, null);
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testDir(final String file) {
        try {
            final File f = new File(file);
            if (!f.exists()) {
                return false;
            }
            if (!f.isDirectory()) {
                return false;
            }
            if (!f.canRead()) {
                return false;
            }
        } catch (final Exception e) {
            return false;
        }
        return true;
    }

    private static boolean testExternalNodeRelatedMethods() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t1 = factory.create("((A,B),(C,D))", new NHXParser())[0];
            PhylogenyNode n = t1.getNode("A");
            n = n.getNextExternalNode();
            if (!n.getName().equals("B")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("C")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("D")) {
                return false;
            }
            n = t1.getNode("B");
            while (!n.isLastExternalNode()) {
                n = n.getNextExternalNode();
            }
            final Phylogeny t2 = factory.create("(((A,B),C),D)", new NHXParser())[0];
            n = t2.getNode("A");
            n = n.getNextExternalNode();
            if (!n.getName().equals("B")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("C")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("D")) {
                return false;
            }
            n = t2.getNode("B");
            while (!n.isLastExternalNode()) {
                n = n.getNextExternalNode();
            }
            final Phylogeny t3 = factory.create("(((A,B),(C,D)),((E,F),(G,H)))", new NHXParser())[0];
            n = t3.getNode("A");
            n = n.getNextExternalNode();
            if (!n.getName().equals("B")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("C")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("D")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("E")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("F")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("G")) {
                return false;
            }
            n = n.getNextExternalNode();
            if (!n.getName().equals("H")) {
                return false;
            }
            n = t3.getNode("B");
            while (!n.isLastExternalNode()) {
                n = n.getNextExternalNode();
            }
            final Phylogeny t4 = factory.create("((A,B),(C,D))", new NHXParser())[0];
            for (final PhylogenyNodeIterator iter = t4.iteratorExternalForward(); iter.hasNext(); ) {
                final PhylogenyNode node = iter.next();
            }
            final Phylogeny t5 = factory.create("(((A,B),(C,D)),((E,F),(G,H)))", new NHXParser())[0];
            for (final PhylogenyNodeIterator iter = t5.iteratorExternalForward(); iter.hasNext(); ) {
                final PhylogenyNode node = iter.next();
            }
            final Phylogeny t6 = factory.create("((((((A))),(((B))),((C)),((((D)))),E)),((F)))",
                    new NHXParser())[0];
            final PhylogenyNodeIterator iter = t6.iteratorExternalForward();
            if (!iter.next().getName().equals("A")) {
                return false;
            }
            if (!iter.next().getName().equals("B")) {
                return false;
            }
            if (!iter.next().getName().equals("C")) {
                return false;
            }
            if (!iter.next().getName().equals("D")) {
                return false;
            }
            if (!iter.next().getName().equals("E")) {
                return false;
            }
            if (!iter.next().getName().equals("F")) {
                return false;
            }
            if (iter.hasNext()) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testExtractSNFromNodeName() {
        try {
            if (!ParserUtils.extractScientificNameFromNodeName("BCDO2_Mus_musculus").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("BCDO2 Mus musculus").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_BCDO2").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus musculus musculus BCDO2")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_musculus_BCDO2")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("BCDO2 Mus musculus musculus")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Bcl Mus musculus musculus")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (ParserUtils.extractScientificNameFromNodeName("vcl Mus musculus musculus") != null) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("could_be_anything_Mus_musculus_musculus_BCDO2")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("could_be_anything_Mus_musculus_musculus_Musculus")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (ParserUtils
                    .extractScientificNameFromNodeName("could_be_anything_Mus_musculus_musculus_musculus") != null) {
                return false;
            }
            if (ParserUtils.extractScientificNameFromNodeName("musculus") != null) {
                return false;
            }
            if (ParserUtils.extractScientificNameFromNodeName("mus_musculus") != null) {
                return false;
            }
            if (ParserUtils.extractScientificNameFromNodeName("mus_musculus_musculus") != null) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_musculus_1")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_1").equals("Mus musculus")) {
                return false;
            }
            if (ParserUtils.extractScientificNameFromNodeName("Mus_musculus_bcl") != null) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_BCL").equals("Mus musculus")) {
                return false;
            }
            if (ParserUtils.extractScientificNameFromNodeName("Mus musculus bcl") != null) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus musculus BCL").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus musculus xBCL").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus musculus x1").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName(" -XS12_Mus_musculus_12").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName(" -1234_Mus_musculus_12 affrre e")
                    .equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName(" -1234_Mus_musculus_12_affrre_e")
                    .equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_musculus_2bcl2")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_musculus_2bcl2")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_musculus_bcl2")
                    .equals("Mus musculus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Mus_musculus_123").equals("Mus musculus")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Pilostyles mexicana Mexico Breedlove 27233")
                    .equals("Pilostyles mexicana")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia_coli_strain_K12/DH10B")
                    .equals("Escherichia coli strain K12/DH10B")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia_coli_str_K12/DH10B")
                    .equals("Escherichia coli str. K12/DH10B")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli str. K12/DH10B")
                    .equals("Escherichia coli str. K12/DH10B")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Arabidopsis_lyrata_subsp_lyrata")
                    .equals("Arabidopsis lyrata subsp. lyrata")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Arabidopsis lyrata subsp. lyrata")
                    .equals("Arabidopsis lyrata subsp. lyrata")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Arabidopsis lyrata subsp. lyrata 395")
                    .equals("Arabidopsis lyrata subsp. lyrata")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Arabidopsis lyrata subsp. lyrata bcl2")
                    .equals("Arabidopsis lyrata subsp. lyrata")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Arabidopsis lyrata subsp lyrata bcl2")
                    .equals("Arabidopsis lyrata subsp. lyrata")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Arabidopsis lyrata subspecies lyrata bcl2")
                    .equals("Arabidopsis lyrata subspecies lyrata")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Verbascum sinuatum var. adenosepalum bcl2")
                    .equals("Verbascum sinuatum var. adenosepalum")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli (strain K12)")
                    .equals("Escherichia coli (strain K12)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli (strain K12) bcl2")
                    .equals("Escherichia coli (strain K12)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli (str. K12)")
                    .equals("Escherichia coli (str. K12)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli (str K12)")
                    .equals("Escherichia coli (str. K12)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli (str. K12) bcl2")
                    .equals("Escherichia coli (str. K12)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli (var K12) bcl2")
                    .equals("Escherichia coli (var. K12)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli str. K-12 substr. MG1655star")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli str K-12 substr MG1655star")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils
                    .extractScientificNameFromNodeName("could be anything Escherichia coli str K-12 substr MG1655star")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia coli str K-12 substr MG1655star gene1")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils
                    .extractScientificNameFromNodeName("could be anything Escherichia coli str K-12 substr MG1655star GENE1")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia_coli_str_K-12_substr_MG1655star")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Escherichia_coli_str_K-12_substr_MG1655star")
                    .equals("Escherichia coli str. K-12 substr. MG1655star")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Macrocera sp.").equals("Macrocera sp.")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Macrocera sp. 123").equals("Macrocera sp.")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Macrocera sp. K12").equals("Macrocera sp.")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("something Macrocera sp. K12")
                    .equals("Macrocera sp.")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Macrocera sp").equals("Macrocera sp.")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Sesamum rigidum ssp merenskyanum 07 48")
                    .equals("Sesamum rigidum subsp. merenskyanum")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Sesamum rigidum ssp. merenskyanum")
                    .equals("Sesamum rigidum subsp. merenskyanum")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Sesamum rigidum (ssp. merenskyanum)")
                    .equals("Sesamum rigidum (subsp. merenskyanum)")) {
                return false;
            }
            if (!ParserUtils.extractScientificNameFromNodeName("Sesamum rigidum (ssp merenskyanum)")
                    .equals("Sesamum rigidum (subsp. merenskyanum)")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testExtractTaxonomyDataFromNodeName() {
        try {
            PhylogenyNode n = new PhylogenyNode("tr|B1AM49|B1AM49_HUMAN");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
            n = new PhylogenyNode("tr|B1AM49|B1AM49_HUMAN~1-2");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
            n = new PhylogenyNode("tr|B1AM49|HNRPR_HUMAN");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
            n = new PhylogenyNode("tr|B1AM49|HNRPR_HUMAN|");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
            n = new PhylogenyNode("tr|B1AM49|HNRPR_HUMAN~12");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
            n = new PhylogenyNode("HNRPR_HUMAN");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
            n = new PhylogenyNode("HNRPR_HUMAN_X");
            if (!ParserUtils.extractTaxonomyDataFromNodeName(n, TAXONOMY_EXTRACTION.AGGRESSIVE).equals("HUMAN")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testExtractTaxonomyCodeFromNodeName() {
        try {
            if (ParserUtils.extractTaxonomyCodeFromNodeName("MOUSE",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("SOYBN", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName(" ARATH ", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("ARATH")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName(" ARATH ", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("ARATH")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("RAT", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("RAT")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("RAT", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("RAT")) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("RAT1",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName(" _SOYBN", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("SOYBN", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("qwerty SOYBN", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("qwerty_SOYBN", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("ABCD_SOYBN ", TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("SOYBN", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName(",SOYBN,", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("xxx,SOYBN,xxx", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("xxxSOYBNxxx",
                    TAXONOMY_EXTRACTION.AGGRESSIVE) != null) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("-SOYBN~", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("SOYBN")) {
                return false;
            }
            if (!ParserUtils
                    .extractTaxonomyCodeFromNodeName("NNN8_ECOLI/1-2:0.01", TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT)
                    .equals("ECOLI")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("blagg_9YX45-blag", TAXONOMY_EXTRACTION.AGGRESSIVE)
                    .equals("9YX45")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_MOUSE function = 23445",
                            TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("MOUSE")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_MOUSE+function = 23445",
                            TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("MOUSE")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_MOUSE|function = 23445",
                            TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("MOUSE")) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_MOUSEfunction = 23445",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_MOUSEFunction = 23445",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_RAT function = 23445",
                            TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("RAT")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_RAT function = 23445",
                            TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("RAT")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_RAT|function = 23445",
                            TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("RAT")) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_RATfunction = 23445",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_RATFunction = 23445",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_RAT/1-3", TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("RAT")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_PIG/1-3", TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT)
                    .equals("PIG")) {
                return false;
            }
            if (!ParserUtils
                    .extractTaxonomyCodeFromNodeName("BCL2_MOUSE/1-3", TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED)
                    .equals("MOUSE")) {
                return false;
            }
            if (!ParserUtils.extractTaxonomyCodeFromNodeName("BCL2_MOUSE/1-3", TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT)
                    .equals("MOUSE")) {
                return false;
            }
            if (ParserUtils.extractTaxonomyCodeFromNodeName("_MOUSE ",
                    TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED) != null) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testExtractUniProtKbProteinSeqIdentifier() {
        try {
            PhylogenyNode n = new PhylogenyNode();
            n.setName("tr|B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("tr.B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("tr=B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("tr-B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("tr/B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("tr\\B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("tr_B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName(" tr|B3RJ64 ");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("-tr|B3RJ64-");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("-tr=B3RJ64-");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("_tr=B3RJ64_");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName(" tr_tr|B3RJ64_sp|123 ");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("sp|B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("sp|B3RJ64C");
            if (SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n) != null) {
                return false;
            }
            n.setName("sp B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n.setName("sp|B3RJ6X");
            if (SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n) != null) {
                return false;
            }
            n.setName("sp|B3RJ6");
            if (SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n) != null) {
                return false;
            }
            n.setName("K1PYK7_CRAGI");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_CRAGI")) {
                return false;
            }
            n.setName("K1PYK7_PEA");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_PEA")) {
                return false;
            }
            n.setName("K1PYK7_RAT");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_RAT")) {
                return false;
            }
            n.setName("K1PYK7_PIG");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_PIG")) {
                return false;
            }
            n.setName("~K1PYK7_PIG~");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_PIG")) {
                return false;
            }
            n.setName("123456_ECOLI-K1PYK7_CRAGI-sp");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_CRAGI")) {
                return false;
            }
            n.setName("K1PYKX_CRAGI");
            if (SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n) != null) {
                return false;
            }
            n.setName("XXXXX_CRAGI");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("XXXXX_CRAGI")) {
                return false;
            }
            n.setName("tr|H3IB65|H3IB65_STRPU~2-2");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("H3IB65")) {
                return false;
            }
            n.setName("jgi|Lacbi2|181470|Lacbi1.estExt_GeneWisePlus_human.C_10729~2-3");
            if (SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n) != null) {
                return false;
            }
            n.setName("sp|Q86U06|RBM23_HUMAN~2-2");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("Q86U06")) {
                return false;
            }
            n = new PhylogenyNode();
            org.forester.phylogeny.data.Sequence seq = new org.forester.phylogeny.data.Sequence();
            seq.setSymbol("K1PYK7_CRAGI");
            n.getNodeData().addSequence(seq);
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_CRAGI")) {
                return false;
            }
            seq.setSymbol("tr|B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n = new PhylogenyNode();
            seq = new org.forester.phylogeny.data.Sequence();
            seq.setName("K1PYK7_CRAGI");
            n.getNodeData().addSequence(seq);
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK7_CRAGI")) {
                return false;
            }
            seq.setName("tr|B3RJ64");
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n = new PhylogenyNode();
            seq = new org.forester.phylogeny.data.Sequence();
            seq.setAccession(new Accession("K1PYK8_CRAGI", "?"));
            n.getNodeData().addSequence(seq);
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("K1PYK8_CRAGI")) {
                return false;
            }
            n = new PhylogenyNode();
            seq = new org.forester.phylogeny.data.Sequence();
            seq.setAccession(new Accession("tr|B3RJ64", "?"));
            n.getNodeData().addSequence(seq);
            if (!SequenceAccessionTools.obtainUniProtAccessorFromDataFields(n).equals("B3RJ64")) {
                return false;
            }
            n = new PhylogenyNode();
            n.setName("ACP19736");
            if (!SequenceAccessionTools.obtainGenbankAccessorFromDataFields(n).equals("ACP19736")) {
                return false;
            }
            n = new PhylogenyNode();
            n.setName("|ACP19736|");
            if (!SequenceAccessionTools.obtainGenbankAccessorFromDataFields(n).equals("ACP19736")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testFastaParser() {
        try {
            final FileInputStream fis1 = new FileInputStream(PATH_TO_TEST_DATA + "fasta_0.fasta");
            if (!FastaParser.isLikelyFasta(fis1)) {
                fis1.close();
                return false;
            } else {
                fis1.close();
            }
            final FileInputStream fis2 = new FileInputStream(PATH_TO_TEST_DATA + "msa_3.txt");
            if (FastaParser.isLikelyFasta(fis2)) {
                fis2.close();
                return false;
            } else {
                fis2.close();
            }
            final Msa msa_0 = FastaParser.parseMsa(new FileInputStream(PATH_TO_TEST_DATA + "fasta_0.fasta"));
            if (!msa_0.getSequenceAsString(0).toString().equalsIgnoreCase("ACGTGKXFMFDMXEXXXSFMFMF")) {
                return false;
            }
            if (!msa_0.getIdentifier(0).equals("one dumb")) {
                return false;
            }
            if (!msa_0.getSequenceAsString(1).toString().equalsIgnoreCase("DKXASDFXSFXFKFKSXDFKSLX")) {
                return false;
            }
            if (!msa_0.getSequenceAsString(2).toString().equalsIgnoreCase("SXDFKSXLFSFPWEXPROWXERR")) {
                return false;
            }
            if (!msa_0.getSequenceAsString(3).toString().equalsIgnoreCase("AAAAAAAAAAAAAAAAAAAAAAA")) {
                return false;
            }
            if (!msa_0.getSequenceAsString(4).toString().equalsIgnoreCase("DDDDDDDDDDDDDDDDDDDDAXF")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testGenbankAccessorParsing() {
        //The format for GenBank Accession numbers are:
        //Nucleotide: 1 letter + 5 numerals OR 2 letters + 6 numerals
        //Protein:    3 letters + 5 numerals
        //http://www.ncbi.nlm.nih.gov/Sequin/acc.html
        if (!SequenceAccessionTools.parseGenbankAccessorFromString("AY423861").equals("AY423861")) {
            return false;
        }
        if (!SequenceAccessionTools.parseGenbankAccessorFromString(".AY423861.2").equals("AY423861.2")) {
            return false;
        }
        if (!SequenceAccessionTools.parseGenbankAccessorFromString("345_.AY423861.24_345")
                .equals("AY423861.24")) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("AAY423861") != null) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("AY4238612") != null) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("AAY4238612") != null) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("Y423861") != null) {
            return false;
        }
        if (!SequenceAccessionTools.parseGenbankAccessorFromString("S12345").equals("S12345")) {
            return false;
        }
        if (!SequenceAccessionTools.parseGenbankAccessorFromString("|S12345|").equals("S12345")) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("|S123456") != null) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("ABC123456") != null) {
            return false;
        }
        if (!SequenceAccessionTools.parseGenbankAccessorFromString("ABC12345").equals("ABC12345")) {
            return false;
        }
        if (!SequenceAccessionTools.parseGenbankAccessorFromString("&ABC12345&").equals("ABC12345")) {
            return false;
        }
        if (SequenceAccessionTools.parseGenbankAccessorFromString("ABCD12345") != null) {
            return false;
        }

        final String s = "Alphacoronavirus_2|ADI80513.1|D9J1Z4|HM245925|WD1127|1998_01_01|Weasel|USA|NA|spike_protein";
        final Accession acc = SequenceAccessionTools.parseAccessorFromString_GenbankProteinPriority(s);
        if (!acc.getValue().equals("ADI80513.1")) {
            return false;
        }
        final String s2 = " Severe_acute_respiratory_syndrome_related_coronavirus|NA|MT325582|QIZ15801.1|SARS_CoV_2/human/USA/MA_0020/2020|2020_03_05|Human|USA|S|surface_glycoprotein";
        final Accession acc2 = SequenceAccessionTools.parseAccessorFromString_GenbankProteinPriority(s2);
        if (!acc2.getValue().equals("QIZ15801.1")) {
            return false;
        }
        return true;
    }

    private static boolean testGeneralMsaParser() {
        try {
            final String msa_str_0 = "seq1 abcd\n\nseq2 efgh\n";
            final Msa msa_0 = GeneralMsaParser.parseMsa(new ByteArrayInputStream(msa_str_0.getBytes()));
            final String msa_str_1 = "seq1 abc\nseq2 ghi\nseq1 def\nseq2 jkm\n";
            final Msa msa_1 = GeneralMsaParser.parseMsa(new ByteArrayInputStream(msa_str_1.getBytes()));
            final String msa_str_2 = "seq1 abc\nseq2 ghi\n\ndef\njkm\n";
            final Msa msa_2 = GeneralMsaParser.parseMsa(new ByteArrayInputStream(msa_str_2.getBytes()));
            final String msa_str_3 = "seq1 abc\n def\nseq2 ghi\n jkm\n";
            final Msa msa_3 = GeneralMsaParser.parseMsa(new ByteArrayInputStream(msa_str_3.getBytes()));
            if (!msa_1.getSequenceAsString(0).toString().equalsIgnoreCase("abcdef")) {
                return false;
            }
            if (!msa_1.getSequenceAsString(1).toString().equalsIgnoreCase("ghixkm")) {
                return false;
            }
            if (!msa_1.getIdentifier(0).toString().equals("seq1")) {
                return false;
            }
            if (!msa_1.getIdentifier(1).toString().equals("seq2")) {
                return false;
            }
            if (!msa_2.getSequenceAsString(0).toString().equalsIgnoreCase("abcdef")) {
                return false;
            }
            if (!msa_2.getSequenceAsString(1).toString().equalsIgnoreCase("ghixkm")) {
                return false;
            }
            if (!msa_2.getIdentifier(0).toString().equals("seq1")) {
                return false;
            }
            if (!msa_2.getIdentifier(1).toString().equals("seq2")) {
                return false;
            }
            if (!msa_3.getSequenceAsString(0).toString().equalsIgnoreCase("abcdef")) {
                return false;
            }
            if (!msa_3.getSequenceAsString(1).toString().equalsIgnoreCase("ghixkm")) {
                return false;
            }
            if (!msa_3.getIdentifier(0).toString().equals("seq1")) {
                return false;
            }
            if (!msa_3.getIdentifier(1).toString().equals("seq2")) {
                return false;
            }
            final Msa msa_4 = GeneralMsaParser.parseMsa(new FileInputStream(PATH_TO_TEST_DATA + "msa_1.txt"));
            if (!msa_4.getSequenceAsString(0).toString().equalsIgnoreCase("abcdefeeeeeeeexx")) {
                return false;
            }
            if (!msa_4.getSequenceAsString(1).toString().equalsIgnoreCase("efghixffffffffyy")) {
                return false;
            }
            if (!msa_4.getSequenceAsString(2).toString().equalsIgnoreCase("klmnxphhhhhhhhzz")) {
                return false;
            }
            final Msa msa_5 = GeneralMsaParser.parseMsa(new FileInputStream(PATH_TO_TEST_DATA + "msa_2.txt"));
            if (!msa_5.getSequenceAsString(0).toString().equalsIgnoreCase("abcdefxx")) {
                return false;
            }
            if (!msa_5.getSequenceAsString(1).toString().equalsIgnoreCase("efghixyy")) {
                return false;
            }
            if (!msa_5.getSequenceAsString(2).toString().equalsIgnoreCase("klmnxpzz")) {
                return false;
            }
            final Msa msa_6 = GeneralMsaParser.parseMsa(new FileInputStream(PATH_TO_TEST_DATA + "msa_3.txt"));
            if (!msa_6.getSequenceAsString(0).toString().equalsIgnoreCase("abcdefeeeeeeeexx")) {
                return false;
            }
            if (!msa_6.getSequenceAsString(1).toString().equalsIgnoreCase("efghixffffffffyy")) {
                return false;
            }
            if (!msa_6.getSequenceAsString(2).toString().equalsIgnoreCase("klmnxphhhhhhhhzz")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testGeneralTable() {
        try {
            final GeneralTable<Integer, String> t0 = new GeneralTable<>();
            t0.setValue(3, 2, "23");
            t0.setValue(10, 1, "error");
            t0.setValue(10, 1, "110");
            t0.setValue(9, 1, "19");
            t0.setValue(1, 10, "101");
            t0.setValue(10, 10, "1010");
            t0.setValue(100, 10, "10100");
            t0.setValue(0, 0, "00");
            if (!t0.getValue(3, 2).equals("23")) {
                return false;
            }
            if (!t0.getValue(10, 1).equals("110")) {
                return false;
            }
            if (!t0.getValueAsString(1, 10).equals("101")) {
                return false;
            }
            if (!t0.getValueAsString(10, 10).equals("1010")) {
                return false;
            }
            if (!t0.getValueAsString(100, 10).equals("10100")) {
                return false;
            }
            if (!t0.getValueAsString(9, 1).equals("19")) {
                return false;
            }
            if (!t0.getValueAsString(0, 0).equals("00")) {
                return false;
            }
            if (!t0.getValueAsString(49, 4).equals("")) {
                return false;
            }
            if (!t0.getValueAsString(22349, 3434344).equals("")) {
                return false;
            }
            final GeneralTable<String, String> t1 = new GeneralTable<>();
            t1.setValue("3", "2", "23");
            t1.setValue("10", "1", "error");
            t1.setValue("10", "1", "110");
            t1.setValue("9", "1", "19");
            t1.setValue("1", "10", "101");
            t1.setValue("10", "10", "1010");
            t1.setValue("100", "10", "10100");
            t1.setValue("0", "0", "00");
            t1.setValue("qwerty", "zxcvbnm", "asdef");
            if (!t1.getValue("3", "2").equals("23")) {
                return false;
            }
            if (!t1.getValue("10", "1").equals("110")) {
                return false;
            }
            if (!t1.getValueAsString("1", "10").equals("101")) {
                return false;
            }
            if (!t1.getValueAsString("10", "10").equals("1010")) {
                return false;
            }
            if (!t1.getValueAsString("100", "10").equals("10100")) {
                return false;
            }
            if (!t1.getValueAsString("9", "1").equals("19")) {
                return false;
            }
            if (!t1.getValueAsString("0", "0").equals("00")) {
                return false;
            }
            if (!t1.getValueAsString("qwerty", "zxcvbnm").equals("asdef")) {
                return false;
            }
            if (!t1.getValueAsString("49", "4").equals("")) {
                return false;
            }
            if (!t1.getValueAsString("22349", "3434344").equals("")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testGetDistance() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p1 = factory.create("(((A:1,B:2,X:100)ab:3,C:4)abc:5,(D:7,(E:9,F:10)ef:8)def:6)r",
                    new NHXParser())[0];
            if (PhylogenyMethods.calculateDistance(p1.getNode("C"), p1.getNode("C")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("def"), p1.getNode("def")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ef"), p1.getNode("ef")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("r"), p1.getNode("r")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("A")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("B")) != 3) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("B"), p1.getNode("A")) != 3) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("C")) != 8) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("C"), p1.getNode("A")) != 8) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("D")) != 22) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("E")) != 32) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("E"), p1.getNode("A")) != 32) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("F")) != 33) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("F"), p1.getNode("A")) != 33) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("ab")) != 1) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ab"), p1.getNode("A")) != 1) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("abc")) != 4) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("abc"), p1.getNode("A")) != 4) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("r")) != 9) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("r"), p1.getNode("A")) != 9) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("def")) != 15) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("def"), p1.getNode("A")) != 15) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("A"), p1.getNode("ef")) != 23) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ef"), p1.getNode("A")) != 23) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ef"), p1.getNode("def")) != 8) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("def"), p1.getNode("ef")) != 8) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ef"), p1.getNode("r")) != 14) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ef"), p1.getNode("abc")) != 19) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ef"), p1.getNode("ab")) != 22) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("ab"), p1.getNode("ef")) != 22) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p1.getNode("def"), p1.getNode("abc")) != 11) {
                return false;
            }
            final Phylogeny p2 = factory.create("((A:4,B:5,C:6)abc:1,(D:7,E:8,F:9)def:2,(G:10,H:11,I:12)ghi:3)r",
                    new NHXParser())[0];
            if (PhylogenyMethods.calculateDistance(p2.getNode("A"), p2.getNode("B")) != 9) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("A"), p2.getNode("C")) != 10) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("A"), p2.getNode("D")) != 14) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("A"), p2.getNode("ghi")) != 8) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("A"), p2.getNode("I")) != 20) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("G"), p2.getNode("ghi")) != 10) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("r"), p2.getNode("r")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("r"), p2.getNode("G")) != 13) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("G"), p2.getNode("r")) != 13) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("G"), p2.getNode("H")) != 21) {
                return false;
            }
            if (PhylogenyMethods.calculateDistance(p2.getNode("G"), p2.getNode("I")) != 22) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testGetLCA() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p1 = factory.create("((((((A,B)ab,C)abc,D)abcd,E)abcde,F)abcdef,(G,H)gh)abcdefgh",
                    new NHXParser())[0];
            final PhylogenyNode A = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("A"));
            if (!A.getName().equals("A")) {
                return false;
            }
            final PhylogenyNode gh = PhylogenyMethods.calculateLCA(p1.getNode("gh"), p1.getNode("gh"));
            if (!gh.getName().equals("gh")) {
                return false;
            }
            final PhylogenyNode ab = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("B"));
            if (!ab.getName().equals("ab")) {
                return false;
            }
            final PhylogenyNode ab2 = PhylogenyMethods.calculateLCA(p1.getNode("B"), p1.getNode("A"));
            if (!ab2.getName().equals("ab")) {
                return false;
            }
            final PhylogenyNode gh2 = PhylogenyMethods.calculateLCA(p1.getNode("H"), p1.getNode("G"));
            if (!gh2.getName().equals("gh")) {
                return false;
            }
            final PhylogenyNode gh3 = PhylogenyMethods.calculateLCA(p1.getNode("G"), p1.getNode("H"));
            if (!gh3.getName().equals("gh")) {
                return false;
            }
            final PhylogenyNode abc = PhylogenyMethods.calculateLCA(p1.getNode("C"), p1.getNode("A"));
            if (!abc.getName().equals("abc")) {
                return false;
            }
            final PhylogenyNode abc2 = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("C"));
            if (!abc2.getName().equals("abc")) {
                return false;
            }
            final PhylogenyNode abcd = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("D"));
            if (!abcd.getName().equals("abcd")) {
                return false;
            }
            final PhylogenyNode abcd2 = PhylogenyMethods.calculateLCA(p1.getNode("D"), p1.getNode("A"));
            if (!abcd2.getName().equals("abcd")) {
                return false;
            }
            final PhylogenyNode abcdef = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("F"));
            if (!abcdef.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcdef2 = PhylogenyMethods.calculateLCA(p1.getNode("F"), p1.getNode("A"));
            if (!abcdef2.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcdef3 = PhylogenyMethods.calculateLCA(p1.getNode("ab"), p1.getNode("F"));
            if (!abcdef3.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcdef4 = PhylogenyMethods.calculateLCA(p1.getNode("F"), p1.getNode("ab"));
            if (!abcdef4.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcde = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("E"));
            if (!abcde.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode abcde2 = PhylogenyMethods.calculateLCA(p1.getNode("E"), p1.getNode("A"));
            if (!abcde2.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode r = PhylogenyMethods.calculateLCA(p1.getNode("abcdefgh"), p1.getNode("abcdefgh"));
            if (!r.getName().equals("abcdefgh")) {
                return false;
            }
            final PhylogenyNode r2 = PhylogenyMethods.calculateLCA(p1.getNode("A"), p1.getNode("H"));
            if (!r2.getName().equals("abcdefgh")) {
                return false;
            }
            final PhylogenyNode r3 = PhylogenyMethods.calculateLCA(p1.getNode("H"), p1.getNode("A"));
            if (!r3.getName().equals("abcdefgh")) {
                return false;
            }
            final PhylogenyNode abcde3 = PhylogenyMethods.calculateLCA(p1.getNode("E"), p1.getNode("abcde"));
            if (!abcde3.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode abcde4 = PhylogenyMethods.calculateLCA(p1.getNode("abcde"), p1.getNode("E"));
            if (!abcde4.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode ab3 = PhylogenyMethods.calculateLCA(p1.getNode("ab"), p1.getNode("B"));
            if (!ab3.getName().equals("ab")) {
                return false;
            }
            final PhylogenyNode ab4 = PhylogenyMethods.calculateLCA(p1.getNode("B"), p1.getNode("ab"));
            if (!ab4.getName().equals("ab")) {
                return false;
            }
            final Phylogeny p2 = factory.create("(a,b,(((c,d)cd,e)cde,f)cdef)r", new NHXParser())[0];
            final PhylogenyNode cd = PhylogenyMethods.calculateLCA(p2.getNode("c"), p2.getNode("d"));
            if (!cd.getName().equals("cd")) {
                return false;
            }
            final PhylogenyNode cd2 = PhylogenyMethods.calculateLCA(p2.getNode("d"), p2.getNode("c"));
            if (!cd2.getName().equals("cd")) {
                return false;
            }
            final PhylogenyNode cde = PhylogenyMethods.calculateLCA(p2.getNode("c"), p2.getNode("e"));
            if (!cde.getName().equals("cde")) {
                return false;
            }
            final PhylogenyNode cde2 = PhylogenyMethods.calculateLCA(p2.getNode("e"), p2.getNode("c"));
            if (!cde2.getName().equals("cde")) {
                return false;
            }
            final PhylogenyNode cdef = PhylogenyMethods.calculateLCA(p2.getNode("c"), p2.getNode("f"));
            if (!cdef.getName().equals("cdef")) {
                return false;
            }
            final PhylogenyNode cdef2 = PhylogenyMethods.calculateLCA(p2.getNode("d"), p2.getNode("f"));
            if (!cdef2.getName().equals("cdef")) {
                return false;
            }
            final PhylogenyNode cdef3 = PhylogenyMethods.calculateLCA(p2.getNode("f"), p2.getNode("d"));
            if (!cdef3.getName().equals("cdef")) {
                return false;
            }
            final PhylogenyNode rt = PhylogenyMethods.calculateLCA(p2.getNode("c"), p2.getNode("a"));
            if (!rt.getName().equals("r")) {
                return false;
            }
            final Phylogeny p3 = factory
                    .create("((((a,(b,c)bc)abc,(d,e)de)abcde,f)abcdef,(((g,h)gh,(i,j)ij)ghij,k)ghijk,l)",
                            new NHXParser())[0];
            final PhylogenyNode bc_3 = PhylogenyMethods.calculateLCA(p3.getNode("b"), p3.getNode("c"));
            if (!bc_3.getName().equals("bc")) {
                return false;
            }
            final PhylogenyNode ac_3 = PhylogenyMethods.calculateLCA(p3.getNode("a"), p3.getNode("c"));
            if (!ac_3.getName().equals("abc")) {
                return false;
            }
            final PhylogenyNode ad_3 = PhylogenyMethods.calculateLCA(p3.getNode("a"), p3.getNode("d"));
            if (!ad_3.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode af_3 = PhylogenyMethods.calculateLCA(p3.getNode("a"), p3.getNode("f"));
            if (!af_3.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode ag_3 = PhylogenyMethods.calculateLCA(p3.getNode("a"), p3.getNode("g"));
            if (!ag_3.getName().equals("")) {
                return false;
            }
            if (!ag_3.isRoot()) {
                return false;
            }
            final PhylogenyNode al_3 = PhylogenyMethods.calculateLCA(p3.getNode("a"), p3.getNode("l"));
            if (!al_3.getName().equals("")) {
                return false;
            }
            if (!al_3.isRoot()) {
                return false;
            }
            final PhylogenyNode kl_3 = PhylogenyMethods.calculateLCA(p3.getNode("k"), p3.getNode("l"));
            if (!kl_3.getName().equals("")) {
                return false;
            }
            if (!kl_3.isRoot()) {
                return false;
            }
            final PhylogenyNode fl_3 = PhylogenyMethods.calculateLCA(p3.getNode("f"), p3.getNode("l"));
            if (!fl_3.getName().equals("")) {
                return false;
            }
            if (!fl_3.isRoot()) {
                return false;
            }
            final PhylogenyNode gk_3 = PhylogenyMethods.calculateLCA(p3.getNode("g"), p3.getNode("k"));
            if (!gk_3.getName().equals("ghijk")) {
                return false;
            }
            final Phylogeny p4 = factory.create("(a,b,c)r", new NHXParser())[0];
            final PhylogenyNode r_4 = PhylogenyMethods.calculateLCA(p4.getNode("b"), p4.getNode("c"));
            if (!r_4.getName().equals("r")) {
                return false;
            }
            final Phylogeny p5 = factory.create("((a,b),c,d)root", new NHXParser())[0];
            final PhylogenyNode r_5 = PhylogenyMethods.calculateLCA(p5.getNode("a"), p5.getNode("c"));
            if (!r_5.getName().equals("root")) {
                return false;
            }
            final Phylogeny p6 = factory.create("((a,b),c,d)rot", new NHXParser())[0];
            final PhylogenyNode r_6 = PhylogenyMethods.calculateLCA(p6.getNode("c"), p6.getNode("a"));
            if (!r_6.getName().equals("rot")) {
                return false;
            }
            final Phylogeny p7 = factory.create("(((a,b)x,c)x,d,e)rott", new NHXParser())[0];
            final PhylogenyNode r_7 = PhylogenyMethods.calculateLCA(p7.getNode("a"), p7.getNode("e"));
            if (!r_7.getName().equals("rott")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testGetLCA2() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p_a = NHXParser.parse("(a)")[0];
            PhylogenyMethods.preOrderReId(p_a);
            final PhylogenyNode p_a_1 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_a.getNode("a"),
                    p_a.getNode("a"));
            if (!p_a_1.getName().equals("a")) {
                return false;
            }
            final Phylogeny p_b = NHXParser.parse("((a)b)")[0];
            PhylogenyMethods.preOrderReId(p_b);
            final PhylogenyNode p_b_1 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_b.getNode("b"),
                    p_b.getNode("a"));
            if (!p_b_1.getName().equals("b")) {
                return false;
            }
            final PhylogenyNode p_b_2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_b.getNode("a"),
                    p_b.getNode("b"));
            if (!p_b_2.getName().equals("b")) {
                return false;
            }
            final Phylogeny p_c = factory.create("(((a)b)c)", new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p_c);
            final PhylogenyNode p_c_1 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_c.getNode("b"),
                    p_c.getNode("a"));
            if (!p_c_1.getName().equals("b")) {
                return false;
            }
            final PhylogenyNode p_c_2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_c.getNode("a"),
                    p_c.getNode("c"));
            if (!p_c_2.getName().equals("c")) {
                System.out.println(p_c_2.getName());
                System.exit(-1);
                return false;
            }
            final PhylogenyNode p_c_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_c.getNode("a"),
                    p_c.getNode("b"));
            if (!p_c_3.getName().equals("b")) {
                return false;
            }
            final PhylogenyNode p_c_4 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p_c.getNode("c"),
                    p_c.getNode("a"));
            if (!p_c_4.getName().equals("c")) {
                return false;
            }
            final Phylogeny p1 = factory.create("((((((A,B)ab,C)abc,D)abcd,E)abcde,F)abcdef,(G,H)gh)abcdefgh",
                    new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p1);
            final PhylogenyNode A = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("A"));
            if (!A.getName().equals("A")) {
                return false;
            }
            final PhylogenyNode gh = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("gh"),
                    p1.getNode("gh"));
            if (!gh.getName().equals("gh")) {
                return false;
            }
            final PhylogenyNode ab = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("B"));
            if (!ab.getName().equals("ab")) {
                return false;
            }
            final PhylogenyNode ab2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("B"),
                    p1.getNode("A"));
            if (!ab2.getName().equals("ab")) {
                return false;
            }
            final PhylogenyNode gh2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("H"),
                    p1.getNode("G"));
            if (!gh2.getName().equals("gh")) {
                return false;
            }
            final PhylogenyNode gh3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("G"),
                    p1.getNode("H"));
            if (!gh3.getName().equals("gh")) {
                return false;
            }
            final PhylogenyNode abc = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("C"),
                    p1.getNode("A"));
            if (!abc.getName().equals("abc")) {
                return false;
            }
            final PhylogenyNode abc2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("C"));
            if (!abc2.getName().equals("abc")) {
                return false;
            }
            final PhylogenyNode abcd = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("D"));
            if (!abcd.getName().equals("abcd")) {
                return false;
            }
            final PhylogenyNode abcd2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("D"),
                    p1.getNode("A"));
            if (!abcd2.getName().equals("abcd")) {
                return false;
            }
            final PhylogenyNode abcdef = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("F"));
            if (!abcdef.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcdef2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("F"),
                    p1.getNode("A"));
            if (!abcdef2.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcdef3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("ab"),
                    p1.getNode("F"));
            if (!abcdef3.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcdef4 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("F"),
                    p1.getNode("ab"));
            if (!abcdef4.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode abcde = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("E"));
            if (!abcde.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode abcde2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("E"),
                    p1.getNode("A"));
            if (!abcde2.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode r = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("abcdefgh"),
                    p1.getNode("abcdefgh"));
            if (!r.getName().equals("abcdefgh")) {
                return false;
            }
            final PhylogenyNode r2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("A"),
                    p1.getNode("H"));
            if (!r2.getName().equals("abcdefgh")) {
                return false;
            }
            final PhylogenyNode r3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("H"),
                    p1.getNode("A"));
            if (!r3.getName().equals("abcdefgh")) {
                return false;
            }
            final PhylogenyNode abcde3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("E"),
                    p1.getNode("abcde"));
            if (!abcde3.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode abcde4 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("abcde"),
                    p1.getNode("E"));
            if (!abcde4.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode ab3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("ab"),
                    p1.getNode("B"));
            if (!ab3.getName().equals("ab")) {
                return false;
            }
            final PhylogenyNode ab4 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p1.getNode("B"),
                    p1.getNode("ab"));
            if (!ab4.getName().equals("ab")) {
                return false;
            }
            final Phylogeny p2 = factory.create("(a,b,(((c,d)cd,e)cde,f)cdef)r", new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p2);
            final PhylogenyNode cd = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("c"),
                    p2.getNode("d"));
            if (!cd.getName().equals("cd")) {
                return false;
            }
            final PhylogenyNode cd2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("d"),
                    p2.getNode("c"));
            if (!cd2.getName().equals("cd")) {
                return false;
            }
            final PhylogenyNode cde = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("c"),
                    p2.getNode("e"));
            if (!cde.getName().equals("cde")) {
                return false;
            }
            final PhylogenyNode cde2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("e"),
                    p2.getNode("c"));
            if (!cde2.getName().equals("cde")) {
                return false;
            }
            final PhylogenyNode cdef = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("c"),
                    p2.getNode("f"));
            if (!cdef.getName().equals("cdef")) {
                return false;
            }
            final PhylogenyNode cdef2 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("d"),
                    p2.getNode("f"));
            if (!cdef2.getName().equals("cdef")) {
                return false;
            }
            final PhylogenyNode cdef3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("f"),
                    p2.getNode("d"));
            if (!cdef3.getName().equals("cdef")) {
                return false;
            }
            final PhylogenyNode rt = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p2.getNode("c"),
                    p2.getNode("a"));
            if (!rt.getName().equals("r")) {
                return false;
            }
            final Phylogeny p3 = factory
                    .create("((((a,(b,c)bc)abc,(d,e)de)abcde,f)abcdef,(((g,h)gh,(i,j)ij)ghij,k)ghijk,l)",
                            new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p3);
            final PhylogenyNode bc_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("b"),
                    p3.getNode("c"));
            if (!bc_3.getName().equals("bc")) {
                return false;
            }
            final PhylogenyNode ac_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("a"),
                    p3.getNode("c"));
            if (!ac_3.getName().equals("abc")) {
                return false;
            }
            final PhylogenyNode ad_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("a"),
                    p3.getNode("d"));
            if (!ad_3.getName().equals("abcde")) {
                return false;
            }
            final PhylogenyNode af_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("a"),
                    p3.getNode("f"));
            if (!af_3.getName().equals("abcdef")) {
                return false;
            }
            final PhylogenyNode ag_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("a"),
                    p3.getNode("g"));
            if (!ag_3.getName().equals("")) {
                return false;
            }
            if (!ag_3.isRoot()) {
                return false;
            }
            final PhylogenyNode al_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("a"),
                    p3.getNode("l"));
            if (!al_3.getName().equals("")) {
                return false;
            }
            if (!al_3.isRoot()) {
                return false;
            }
            final PhylogenyNode kl_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("k"),
                    p3.getNode("l"));
            if (!kl_3.getName().equals("")) {
                return false;
            }
            if (!kl_3.isRoot()) {
                return false;
            }
            final PhylogenyNode fl_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("f"),
                    p3.getNode("l"));
            if (!fl_3.getName().equals("")) {
                return false;
            }
            if (!fl_3.isRoot()) {
                return false;
            }
            final PhylogenyNode gk_3 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p3.getNode("g"),
                    p3.getNode("k"));
            if (!gk_3.getName().equals("ghijk")) {
                return false;
            }
            final Phylogeny p4 = factory.create("(a,b,c)r", new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p4);
            final PhylogenyNode r_4 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p4.getNode("b"),
                    p4.getNode("c"));
            if (!r_4.getName().equals("r")) {
                return false;
            }
            final Phylogeny p5 = factory.create("((a,b),c,d)root", new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p5);
            final PhylogenyNode r_5 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p5.getNode("a"),
                    p5.getNode("c"));
            if (!r_5.getName().equals("root")) {
                return false;
            }
            final Phylogeny p6 = factory.create("((a,b),c,d)rot", new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p6);
            final PhylogenyNode r_6 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p6.getNode("c"),
                    p6.getNode("a"));
            if (!r_6.getName().equals("rot")) {
                return false;
            }
            final Phylogeny p7 = factory.create("(((a,b)x,c)x,d,e)rott", new NHXParser())[0];
            PhylogenyMethods.preOrderReId(p7);
            final PhylogenyNode r_7 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p7.getNode("a"),
                    p7.getNode("e"));
            if (!r_7.getName().equals("rott")) {
                return false;
            }
            final PhylogenyNode r_71 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p7.getNode("e"),
                    p7.getNode("a"));
            if (!r_71.getName().equals("rott")) {
                return false;
            }
            final PhylogenyNode r_72 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p7.getNode("e"),
                    p7.getNode("rott"));
            if (!r_72.getName().equals("rott")) {
                return false;
            }
            final PhylogenyNode r_73 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p7.getNode("rott"),
                    p7.getNode("a"));
            if (!r_73.getName().equals("rott")) {
                return false;
            }
            final PhylogenyNode r_74 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p7.getNode("rott"),
                    p7.getNode("rott"));
            if (!r_74.getName().equals("rott")) {
                return false;
            }
            final PhylogenyNode r_75 = PhylogenyMethods.calculateLCAonTreeWithIdsInPreOrder(p7.getNode("e"),
                    p7.getNode("e"));
            if (!r_75.getName().equals("e")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testHmmscanOutputParser() {
        final String test_dir = Test.PATH_TO_TEST_DATA;
        try {
            final HmmscanPerDomainTableParser parser1 = new HmmscanPerDomainTableParser(new File(test_dir
                    + ForesterUtil.getFileSeparator() + "hmmscan30b3_output_1"),
                    "MONBR",
                    INDIVIDUAL_SCORE_CUTOFF.NONE);
            parser1.parse();
            final HmmscanPerDomainTableParser parser2 = new HmmscanPerDomainTableParser(new File(test_dir
                    + ForesterUtil.getFileSeparator() + "hmmscan30b3_output_2"),
                    "MONBR",
                    INDIVIDUAL_SCORE_CUTOFF.NONE);
            final List<Protein> proteins = parser2.parse();
            if (parser2.getProteinsEncountered() != 4) {
                return false;
            }
            if (proteins.size() != 4) {
                return false;
            }
            if (parser2.getDomainsEncountered() != 69) {
                return false;
            }
            if (parser2.getDomainsIgnoredDueToDuf() != 0) {
                return false;
            }
            if (parser2.getDomainsIgnoredDueToFsEval() != 0) {
                return false;
            }
            if (parser2.getDomainsIgnoredDueToIEval() != 0) {
                return false;
            }
            final Protein p1 = proteins.get(0);
            if (p1.getNumberOfProteinDomains() != 15) {
                return false;
            }
            if (p1.getLength() != 850) {
                return false;
            }
            final Protein p2 = proteins.get(1);
            if (p2.getNumberOfProteinDomains() != 51) {
                return false;
            }
            if (p2.getLength() != 1291) {
                return false;
            }
            final Protein p3 = proteins.get(2);
            if (p3.getNumberOfProteinDomains() != 2) {
                return false;
            }
            final Protein p4 = proteins.get(3);
            if (p4.getNumberOfProteinDomains() != 1) {
                return false;
            }
            if (!p4.getProteinDomain(0).getDomainId().toString().equals("DNA_pol_B_new")) {
                return false;
            }
            if (p4.getProteinDomain(0).getFrom() != 51) {
                return false;
            }
            if (p4.getProteinDomain(0).getTo() != 395) {
                return false;
            }
            if (!Test.isEqual(p4.getProteinDomain(0).getPerDomainEvalue(), 1.2e-39)) {
                return false;
            }
            if (!Test.isEqual(p4.getProteinDomain(0).getPerDomainScore(), 135.7)) {
                return false;
            }
            if (!Test.isEqual(p4.getProteinDomain(0).getNumber(), 1)) {
                return false;
            }
            if (!Test.isEqual(p4.getProteinDomain(0).getTotalCount(), 1)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testLastExternalNodeMethods() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final char[] a0 = {'(', '(', 'A', ',', 'B', ')', ',', '(', 'C', ',', 'D', ')', ')',};
            final Phylogeny t0 = factory.create(a0, new NHXParser())[0];
            final PhylogenyNode n1 = t0.getNode("A");
            if (n1.isLastExternalNode()) {
                return false;
            }
            final PhylogenyNode n2 = t0.getNode("B");
            if (n2.isLastExternalNode()) {
                return false;
            }
            final PhylogenyNode n3 = t0.getNode("C");
            if (n3.isLastExternalNode()) {
                return false;
            }
            final PhylogenyNode n4 = t0.getNode("D");
            if (!n4.isLastExternalNode()) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testLevelOrderIterator() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((A,B)ab,(C,D)cd)r", new NHXParser())[0];
            PhylogenyNodeIterator it0;
            for (it0 = t0.iteratorLevelOrder(); it0.hasNext(); ) {
                it0.next();
            }
            for (it0.reset(); it0.hasNext(); ) {
                it0.next();
            }
            final PhylogenyNodeIterator it = t0.iteratorLevelOrder();
            if (!it.next().getName().equals("r")) {
                return false;
            }
            if (!it.next().getName().equals("ab")) {
                return false;
            }
            if (!it.next().getName().equals("cd")) {
                return false;
            }
            if (!it.next().getName().equals("A")) {
                return false;
            }
            if (!it.next().getName().equals("B")) {
                return false;
            }
            if (!it.next().getName().equals("C")) {
                return false;
            }
            if (!it.next().getName().equals("D")) {
                return false;
            }
            if (it.hasNext()) {
                return false;
            }
            final Phylogeny t2 = factory.create("(((1,2,(a,(X,Y,Z)b)3,4,5,6)A,B,C)abc,(D,E,(f1,(f21)f2,f3)F,G)defg)r",
                    new NHXParser())[0];
            PhylogenyNodeIterator it2;
            for (it2 = t2.iteratorLevelOrder(); it2.hasNext(); ) {
                it2.next();
            }
            for (it2.reset(); it2.hasNext(); ) {
                it2.next();
            }
            final PhylogenyNodeIterator it3 = t2.iteratorLevelOrder();
            if (!it3.next().getName().equals("r")) {
                return false;
            }
            if (!it3.next().getName().equals("abc")) {
                return false;
            }
            if (!it3.next().getName().equals("defg")) {
                return false;
            }
            if (!it3.next().getName().equals("A")) {
                return false;
            }
            if (!it3.next().getName().equals("B")) {
                return false;
            }
            if (!it3.next().getName().equals("C")) {
                return false;
            }
            if (!it3.next().getName().equals("D")) {
                return false;
            }
            if (!it3.next().getName().equals("E")) {
                return false;
            }
            if (!it3.next().getName().equals("F")) {
                return false;
            }
            if (!it3.next().getName().equals("G")) {
                return false;
            }
            if (!it3.next().getName().equals("1")) {
                return false;
            }
            if (!it3.next().getName().equals("2")) {
                return false;
            }
            if (!it3.next().getName().equals("3")) {
                return false;
            }
            if (!it3.next().getName().equals("4")) {
                return false;
            }
            if (!it3.next().getName().equals("5")) {
                return false;
            }
            if (!it3.next().getName().equals("6")) {
                return false;
            }
            if (!it3.next().getName().equals("f1")) {
                return false;
            }
            if (!it3.next().getName().equals("f2")) {
                return false;
            }
            if (!it3.next().getName().equals("f3")) {
                return false;
            }
            if (!it3.next().getName().equals("a")) {
                return false;
            }
            if (!it3.next().getName().equals("b")) {
                return false;
            }
            if (!it3.next().getName().equals("f21")) {
                return false;
            }
            if (!it3.next().getName().equals("X")) {
                return false;
            }
            if (!it3.next().getName().equals("Y")) {
                return false;
            }
            if (!it3.next().getName().equals("Z")) {
                return false;
            }
            if (it3.hasNext()) {
                return false;
            }
            final Phylogeny t4 = factory.create("((((D)C)B)A)r", new NHXParser())[0];
            PhylogenyNodeIterator it4;
            for (it4 = t4.iteratorLevelOrder(); it4.hasNext(); ) {
                it4.next();
            }
            for (it4.reset(); it4.hasNext(); ) {
                it4.next();
            }
            final PhylogenyNodeIterator it5 = t4.iteratorLevelOrder();
            if (!it5.next().getName().equals("r")) {
                return false;
            }
            if (!it5.next().getName().equals("A")) {
                return false;
            }
            if (!it5.next().getName().equals("B")) {
                return false;
            }
            if (!it5.next().getName().equals("C")) {
                return false;
            }
            if (!it5.next().getName().equals("D")) {
                return false;
            }
            final Phylogeny t5 = factory.create("A", new NHXParser())[0];
            PhylogenyNodeIterator it6;
            for (it6 = t5.iteratorLevelOrder(); it6.hasNext(); ) {
                it6.next();
            }
            for (it6.reset(); it6.hasNext(); ) {
                it6.next();
            }
            final PhylogenyNodeIterator it7 = t5.iteratorLevelOrder();
            if (!it7.next().getName().equals("A")) {
                return false;
            }
            if (it.hasNext()) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testMafft(final String path) {
        try {
            final List<String> opts = new ArrayList<>();
            opts.add("--maxiterate");
            opts.add("1000");
            opts.add("--localpair");
            opts.add("--quiet");
            Msa msa = null;
            final MsaInferrer mafft = Mafft.createInstance(path);
            msa = mafft.infer(new File(PATH_TO_TEST_DATA + "ncbi_sn.fasta"), opts);
            if ((msa == null) || (msa.getLength() < 20) || (msa.getNumberOfSequences() != 19)) {
                return false;
            }
            if (!msa.getIdentifier(0).toString().equals("a")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testMidpointrooting() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("(A:1,B:4,C:2,D:2,E:6,F:1,G:1,H:1)", new NHXParser())[0];
            if (!PhylogenyMethods.midpointRoot(t0)) {
                return false; // rooted -> true
            }
            // the no-ops (no branch lengths; a single tip) report false and leave the tree as it was
            final Phylogeny no_lengths = factory.create("((A,B),(C,D))", new NHXParser())[0];
            if (PhylogenyMethods.midpointRoot(no_lengths)
                    || !no_lengths.toNewHampshire().equals("((A,B),(C,D));")) {
                return false;
            }
            if (PhylogenyMethods.midpointRoot(factory.create("(A:1)", new NHXParser())[0])) {
                return false;
            }
            if (!isEqual(t0.getNode("E").getDistanceToParent(), 5)) {
                return false;
            }
            if (!isEqual(t0.getNode("B").getDistanceToParent(), 4)) {
                return false;
            }
            if (!isEqual(PhylogenyMethods.calculateLCA(t0.getNode("F"), t0.getNode("G")).getDistanceToParent(),
                    1)) {
                return false;
            }
            final Phylogeny t1 = factory.create("((A:1,B:2)AB:1[&&NHX:B=55],(C:3,D:4)CD:3[&&NHX:B=10])ABCD:0.5",
                    new NHXParser())[0];
            if (!t1.isRooted()) {
                return false;
            }
            PhylogenyMethods.midpointRoot(t1);
            if (!isEqual(t1.getNode("A").getDistanceToParent(), 1)) {
                return false;
            }
            if (!isEqual(t1.getNode("B").getDistanceToParent(), 2)) {
                return false;
            }
            if (!isEqual(t1.getNode("C").getDistanceToParent(), 3)) {
                return false;
            }
            if (!isEqual(t1.getNode("D").getDistanceToParent(), 4)) {
                return false;
            }
            if (!isEqual(t1.getNode("CD").getDistanceToParent(), 1)) {
                return false;
            }
            if (!isEqual(t1.getNode("AB").getDistanceToParent(), 3)) {
                return false;
            }
            t1.reRoot(t1.getNode("A"));
            PhylogenyMethods.midpointRoot(t1);
            if (!isEqual(t1.getNode("A").getDistanceToParent(), 1)) {
                return false;
            }
            if (!isEqual(t1.getNode("B").getDistanceToParent(), 2)) {
                return false;
            }
            if (!isEqual(t1.getNode("C").getDistanceToParent(), 3)) {
                return false;
            }
            if (!isEqual(t1.getNode("D").getDistanceToParent(), 4)) {
                return false;
            }
            if (!isEqual(t1.getNode("CD").getDistanceToParent(), 1)) {
                System.exit(-1);
                return false;
            }
            if (!isEqual(t1.getNode("AB").getDistanceToParent(), 3)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testRound() {
        if (!isEqual(ForesterUtil.round(3.14159, 3), 3.142)) {
            return false;
        }
        if (!isEqual(ForesterUtil.round(2.5, 0), 3.0)) { // HALF_UP
            return false;
        }
        if (!isEqual(ForesterUtil.round(1.2349, 2), 1.23)) {
            return false;
        }
        // non-finite inputs must pass through instead of throwing (would crash value rendering)
        if (!Double.isNaN(ForesterUtil.round(Double.NaN, 3))) {
            return false;
        }
        if (ForesterUtil.round(Double.POSITIVE_INFINITY, 3) != Double.POSITIVE_INFINITY) {
            return false;
        }
        if (ForesterUtil.round(Double.NEGATIVE_INFINITY, 3) != Double.NEGATIVE_INFINITY) {
            return false;
        }
        return true;
    }

    private static boolean hasConfidenceOfType(final Phylogeny phy, final String type) {
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(phy)) {
            for (final org.forester.phylogeny.data.Confidence c : nd.getBranchData().getConfidences()) {
                if (type.equals(c.getType())) {
                    return true;
                }
            }
        }
        return false;
    }

    private static boolean hasOtherConfidence(final Phylogeny phy, final String type) {
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(phy)) {
            for (final org.forester.phylogeny.data.Confidence c : nd.getBranchData().getConfidences()) {
                if (!type.equals(c.getType())) {
                    return true;
                }
            }
        }
        return false;
    }

    private static double madConfidence(final PhylogenyNode node) {
        for (final org.forester.phylogeny.data.Confidence c : node.getBranchData().getConfidences()) {
            if (PhylogenyMethods.MAD_CONFIDENCE_TYPE.equals(c.getType())) {
                return c.getValue();
            }
        }
        return Double.NaN;
    }

    private static int madConfidenceCount(final Phylogeny phy) {
        int count = 0;
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(phy)) {
            if (!Double.isNaN(madConfidence(nd))) {
                ++count;
            }
        }
        return count;
    }

    // sorted tip-to-root distances -- a rooting "fingerprint" for comparing two rootings
    private static double[] sortedTipDepths(final Phylogeny phy) {
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        final double[] depths = new double[tips.size()];
        for (int i = 0; i < tips.size(); ++i) {
            depths[i] = distToRoot(tips.get(i));
        }
        java.util.Arrays.sort(depths);
        return depths;
    }

    private static double distToRoot(final PhylogenyNode node) {
        double d = 0;
        PhylogenyNode n = node;
        while (!n.isRoot()) {
            d += (n.getDistanceToParent() > 0 ? n.getDistanceToParent() : 0);
            n = n.getParent();
        }
        return d;
    }

    // MAD rooting is a non-trivial numerical algorithm (an O(n^2) rerooting tree DP), so it is
    // covered from several independent angles. Touching PhylogenyMethods.madRoot without keeping all
    // of these green almost certainly introduces a regression:
    //   - testMADexactCases:        small, hand-verified trees with a known optimal root / support
    //   - testMADguards:            no-op behavior for < 3 tips and for trees without branch lengths
    //   - testMADbranchSupport:     the per-branch confidence annotation contract
    //   - testMADbruteForceEquiv:   THE safety net -- agreement with an independent O(n^3) brute
    //                               force on the chosen root AND every per-branch value, over many
    //                               tree shapes (binary, multifurcating, caterpillar, star) and sizes
    //   - testMADdeterminismEtc:    determinism, structural validity, and finiteness on clock trees
    //   - testMADzeroDistances:     brute-force agreement on trees full of zero-distance tip pairs
    //   - testMADnotWrittenAsSupport: Newick/Nexus/NHX never write a MAD value as the support value
    //   - testMADnotReadAsSupport:  nor do the support helpers read one, or setConfidence overwrite one
    // Rootedness is DECLARED only by phyloXML rooted="..." and Nexus [&R]/[&U]; a plain Newick tree declares nothing,
    // so its isRooted() false is "unknown", not "unrooted". The flag survives copy(); rooting the tree ends "declared
    // unrooted".
    private static boolean testRootednessDeclared() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final File dir = java.nio.file.Files.createTempDirectory("rootedness").toFile();
            final File xml_unrooted = new File(dir, "u.xml");
            final File xml_rooted = new File(dir, "r.xml");
            final File xml_silent = new File(dir, "s.xml");
            final String body = "<clade><clade><name>A</name><branch_length>1</branch_length></clade>"
                    + "<clade><name>B</name><branch_length>1</branch_length></clade>"
                    + "<clade><name>C</name><branch_length>2</branch_length></clade></clade></phylogeny></phyloxml>";
            final String head = "<?xml version=\"1.0\" encoding=\"UTF-8\"?><phyloxml xmlns=\"http://www.phyloxml.org\">";
            java.nio.file.Files.writeString(xml_unrooted.toPath(), head + "<phylogeny rooted=\"false\">" + body);
            java.nio.file.Files.writeString(xml_rooted.toPath(), head + "<phylogeny rooted=\"true\">" + body);
            java.nio.file.Files.writeString(xml_silent.toPath(), head + "<phylogeny>" + body);
            final Phylogeny pu = factory.create(xml_unrooted, PhyloXmlParser.createPhyloXmlParser())[0];
            final Phylogeny pr = factory.create(xml_rooted, PhyloXmlParser.createPhyloXmlParser())[0];
            final Phylogeny ps = factory.create(xml_silent, PhyloXmlParser.createPhyloXmlParser())[0];
            if (!pu.isRootednessDeclared() || !pu.isDeclaredUnrooted() || !pr.isRootednessDeclared()
                    || pr.isDeclaredUnrooted() || ps.isRootednessDeclared() || ps.isDeclaredUnrooted()) {
                return false;
            }
            final File nex_u = new File(dir, "u.nex");
            final File nex_r = new File(dir, "r.nex");
            final File nex_s = new File(dir, "s.nex");
            java.nio.file.Files.writeString(nex_u.toPath(), "#NEXUS\nBEGIN TREES;\nTREE t = [&U] ((A:1,B:1):1,C:2);\nEND;\n");
            java.nio.file.Files.writeString(nex_r.toPath(), "#NEXUS\nBEGIN TREES;\nTREE t = [&R] ((A:1,B:1):1,C:2);\nEND;\n");
            java.nio.file.Files.writeString(nex_s.toPath(), "#NEXUS\nBEGIN TREES;\nTREE t = ((A:1,B:1):1,C:2);\nEND;\n");
            final Phylogeny nu = factory.create(nex_u, new NexusPhylogeniesParser())[0];
            final Phylogeny nr = factory.create(nex_r, new NexusPhylogeniesParser())[0];
            final Phylogeny ns = factory.create(nex_s, new NexusPhylogeniesParser())[0];
            if (!nu.isDeclaredUnrooted() || !nr.isRootednessDeclared() || nr.isDeclaredUnrooted()
                    || ns.isRootednessDeclared()) {
                return false;
            }
            final Phylogeny newick = factory.create("((A:1,B:1):1,C:2)", new NHXParser())[0];
            if (newick.isRootednessDeclared() || newick.isDeclaredUnrooted()) {
                return false; // plain Newick declares nothing
            }
            if (!pu.copy().isDeclaredUnrooted() || !pu.copyShallow().isDeclaredUnrooted()) {
                return false;
            }
            pu.reRoot(pu.getNode("C"));
            if (pu.isDeclaredUnrooted() || !pu.isRootednessDeclared()) {
                return false; // rooting it ends "declared unrooted"
            }
            return true;
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
    }

    private static boolean testMADrooting() {
        try {
            return testMADexactCases() && testMADguards() && testMADbranchSupport()
                    && testMADbruteForceEquiv() && testMADdeterminismEtc() && testMADzeroDistances()
                    && testMADnearZeroDistances() && testMADnotWrittenAsSupport() && testMADnotReadAsSupport();
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
    }

    private static boolean testMADexactCases() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        // 3-taxon unrooted star with one long branch: the clock root sits 2.5 from C, leaving every
        // tip 2.5 from the root (an exact, hand-verifiable minimal-deviation rooting).
        final Phylogeny t0 = factory.create("(A:1,B:1,C:4)", new NHXParser())[0];
        if (!PhylogenyMethods.madRoot(t0)) {
            return false; // rooted -> true
        }
        if (t0.getRoot().getNumberOfDescendants() != 2) {
            return false;
        }
        if (!isEqual(t0.getNode("C").getDistanceToParent(), 2.5)) {
            return false;
        }
        if (!isEqual(distToRoot(t0.getNode("A")), 2.5) || !isEqual(distToRoot(t0.getNode("B")), 2.5)
                || !isEqual(distToRoot(t0.getNode("C")), 2.5)) {
            return false;
        }
        // symmetric balanced tree: the MAD root is the central branch's midpoint, leaving every tip
        // equidistant (2) from the root.
        final Phylogeny t1 = factory.create("((A:1,B:1):1,(C:1,D:1):1)", new NHXParser())[0];
        PhylogenyMethods.madRoot(t1);
        for (final String tip : new String[] { "A", "B", "C", "D" }) {
            if (!isEqual(distToRoot(t1.getNode(tip)), 2.0)) {
                return false;
            }
        }
        // asymmetric 4-taxon tree with a known answer: the unrooted tree A,B | (X) | C with D pulled
        // out on a long branch -- the optimal root is on the long D branch; reuse the brute force.
        if (!validateMadAgainstBruteForce(factory.create("((A:1,B:1):1,(C:1,D:6):1)", new NHXParser())[0])) {
            return false;
        }
        return true;
    }

    private static boolean testMADguards() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        // no-op (no exception, topology intact) for < 3 tips and for trees without branch lengths
        // (each no-op reports false, so the GUI writes no provenance sentence for it)
        final Phylogeny t2 = factory.create("(A:1,B:1)", new NHXParser())[0];
        if (PhylogenyMethods.madRoot(t2) || (t2.getNumberOfExternalNodes() != 2)) {
            return false;
        }
        final Phylogeny t3 = factory.create("((A,B),(C,D))", new NHXParser())[0];
        if (PhylogenyMethods.madRoot(t3) || (t3.getNumberOfExternalNodes() != 4)
                || hasConfidenceOfType(t3, "MAD")) {
            return false; // no branch lengths -> no rooting and no MAD annotations
        }
        final Phylogeny two = randomTree(2, 1, 2); // below the 3-tip minimum
        if (PhylogenyMethods.madRoot(two) || (two.getNumberOfExternalNodes() != 2)
                || (madConfidenceCount(two) != 0)) {
            return false; // a no-op: tree intact, no MAD annotations
        }
        if (PhylogenyMethods.madRoot(null)) {
            return false;
        }
        return true;
    }

    private static boolean testMADbranchSupport() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        // MAD support is attached to INTERNAL branches only; the winning (root) branch is ~0 here (a
        // perfect clock root). The root edge is the pendant branch to leaf C, so its internal half --
        // the {A,B} clade branch -- carries the value; leaf branches are not annotated.
        final Phylogeny t0 = factory.create("(A:1,B:1,C:4)", new NHXParser())[0];
        PhylogenyMethods.madRoot(t0);
        if (!Double.isNaN(madConfidence(t0.getNode("C")))) {
            return false; // terminal branches are not annotated
        }
        double min_internal = Double.POSITIVE_INFINITY;
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(t0)) {
            if (nd.isRoot()) {
                continue;
            }
            final double m = madConfidence(nd);
            if (nd.isExternal()) {
                if (!Double.isNaN(m)) {
                    return false; // no terminal annotations
                }
            }
            else {
                if (Double.isNaN(m)) {
                    return false; // every internal branch is annotated
                }
                min_internal = Math.min(min_internal, m);
            }
        }
        if (min_internal > 1e-6) {
            return false; // the winning (clock) root branch is ~0
        }
        // removeMadConfidences strips MAD support (used when the tree is rerooted otherwise) but
        // keeps other confidences (here the bootstrap values)
        final Phylogeny t4 = factory.create("((A:1,B:2)x:1[&&NHX:B=80],(C:3,D:4)y:1[&&NHX:B=90])",
                new NHXParser())[0];
        PhylogenyMethods.madRoot(t4);
        if (!hasConfidenceOfType(t4, "MAD") || !hasOtherConfidence(t4, "MAD")) {
            return false; // both MAD and the bootstrap confidences present after MAD rooting
        }
        PhylogenyMethods.removeMadConfidences(t4);
        if (hasConfidenceOfType(t4, "MAD") || !hasOtherConfidence(t4, "MAD")) {
            return false; // MAD gone, bootstrap kept
        }
        return true;
    }

    // The core safety net: the fast O(n^2) madRoot must agree -- on the chosen root AND on every
    // per-branch support value -- with an independent O(n^3) brute force, across many tree shapes
    // and sizes. A regression in the (subtle) rerooting DP shows up here.
    private static boolean testMADbruteForceEquiv() {
        for (final long seed : new long[] { 1, 2, 3, 5, 7, 11, 13, 23 }) {
            for (final int n : new int[] { 4, 5, 6, 8, 11, 14, 18 }) {
                if (!validateMadAgainstBruteForce(randomTree(n, seed, 2))) {
                    return false; // binary tree, bifurcating root
                }
                if (!validateMadAgainstBruteForce(randomTree(n, seed, 3))) {
                    return false; // multifurcating (degree-3) root
                }
                if (!validateMadAgainstBruteForce(randomMultifurcatingTree(n, seed))) {
                    return false; // internal polytomies
                }
                if (!validateMadAgainstBruteForce(caterpillarTree(n, seed))) {
                    return false; // deeply unbalanced (stresses the rerooting recursion)
                }
            }
            if (!validateMadAgainstBruteForce(starTree(6, seed))) {
                return false; // every branch is a pendant branch
            }
        }
        return true;
    }

    private static boolean testMADdeterminismEtc() {
        // running MAD twice on identical input must yield an identical rooting (e.g. tie-breaking
        // must not depend on hash-map iteration order)
        for (final long seed : new long[] { 1, 2, 3, 4 }) {
            final Phylogeny a = randomTree(16, seed, 2);
            final Phylogeny b = a.copy();
            PhylogenyMethods.madRoot(a);
            PhylogenyMethods.madRoot(b);
            final double[] da = sortedTipDepths(a);
            final double[] db = sortedTipDepths(b);
            for (int i = 0; i < da.length; ++i) {
                if (Math.abs(da[i] - db[i]) > 1e-9) {
                    return false;
                }
            }
        }
        // clock-like (ultrametric) trees have many near-zero deviations, where floating-point
        // cancellation could otherwise make sqrt(ssd) a NaN/Infinite support value
        for (final long seed : new long[] { 3, 9, 17, 31, 5, 8, 12 }) {
            final Phylogeny clk = randomClockTree(40, seed);
            PhylogenyMethods.madRoot(clk);
            for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(clk)) {
                if (!nd.isRoot() && nd.isInternal() && !Double.isFinite(madConfidence(nd))) {
                    return false;
                }
            }
        }
        return true;
    }

    // Tip pairs at zero distance (identical sequences on zero-length branches) have no defined
    // deviation and are left out of every sum; the fast DP once still counted them in one constant
    // term, skewing the per-branch values near duplicates (found by the Archaeopteryx.js port).
    private static boolean testMADzeroDistances() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        if (!validateMadAgainstBruteForce(factory.create("((A:0,B:0):0,(C:0,D:1):0)", new NHXParser())[0])) {
            return false;
        }
        int with_zero_pairs = 0;
        int trees = 0;
        for (final long seed : new long[] { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 }) {
            for (final int n : new int[] { 3, 4, 5, 7, 10, 14 }) {
                final Phylogeny phy = randomZeroDistanceTree(n, seed);
                if (PhylogenyMethods.calculateMaxDistanceToRoot(phy) <= 0) {
                    continue; // madRoot's documented no-op
                }
                ++trees;
                if (hasZeroDistanceTipPair(phy)) {
                    ++with_zero_pairs;
                }
                if (!validateMadAgainstBruteForce(phy)) {
                    return false;
                }
            }
        }
        return (trees > 60) && (with_zero_pairs > (trees / 2)); // the fixture really exercises zero pairs
    }

    // Branch lengths near zero but not zero (FastTree writes 5e-9 for "zero") put tip pairs ~1e-8 apart, whose 1/d^2
    // terms used to cancel catastrophically in the fast DP: every per-branch value depended on the current rooting,
    // and a second MAD run moved the root (9 of 10 Flavivirus gene trees). madRoot now leaves out pairs closer than
    // 1e-5 x the tree diameter (a joint rule with Archaeopteryx.js), as the brute force does.
    private static boolean testMADnearZeroDistances() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        // pins the cut-off: the (0, 2e-5) cherry A,B lies closer than 1e-5 x the diameter (~4.5), so it is left out --
        // counted, its pair would add a deviation of 1 -- and the brute force with the same rule agrees
        if (!validateMadAgainstBruteForce(
                factory.create("(((A:0,B:0.00002):1,C:1):1,(D:1,E:1.5):1)", new NHXParser())[0])) {
            return false;
        }
        for (final long seed : new long[] { 1, 2, 3, 4, 5, 6, 7, 8 }) {
            for (final int n : new int[] { 5, 9, 14, 20 }) {
                if (!validateMadAgainstBruteForce(randomZeroDistanceTree(n, seed, 5e-9))) {
                    return false; // tiny cherries AND tiny internal branches
                }
            }
        }
        // a second MAD run lands on the same root (tiny cherries only, so no near-tie between neighbouring branches)
        for (final long seed : new long[] { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 }) {
            final Phylogeny once = randomTinyCherryTree(40 + (int) (seed * 6), seed);
            PhylogenyMethods.madRoot(once);
            final Phylogeny twice = once.copy();
            PhylogenyMethods.madRoot(twice);
            if (!rootSplit(once).equals(rootSplit(twice))) {
                return false;
            }
        }
        return true;
    }

    // the root's children as sets of tip names
    private static java.util.Set<java.util.Set<String>> rootSplit(final Phylogeny phy) {
        final java.util.Set<java.util.Set<String>> sides = new HashSet<>();
        for (final PhylogenyNode child : phy.getRoot().getDescendants()) {
            sides.add(tipNamesUnder(child));
        }
        return sides;
    }

    // a random binary tree with ordinary branch lengths in which about half of the tips come as cherries of two
    // near-identical sequences on 5e-9 branches (FastTree's "zero")
    private static Phylogeny randomTinyCherryTree(final int n_units, final long seed) {
        final java.util.Random r = new java.util.Random(seed);
        final List<PhylogenyNode> active = new ArrayList<>();
        for (int i = 0; i < n_units; ++i) {
            if (r.nextBoolean()) {
                final PhylogenyNode cherry = new PhylogenyNode();
                cherry.addAsChild(madTestLeaf("T" + i + "a", 5e-9));
                cherry.addAsChild(madTestLeaf("T" + i + "b", 5e-9));
                cherry.setDistanceToParent(0.05 + r.nextDouble());
                active.add(cherry);
            }
            else {
                active.add(madTestLeaf("T" + i, 0.05 + r.nextDouble()));
            }
        }
        while (active.size() > 2) {
            final PhylogenyNode x = active.remove(r.nextInt(active.size()));
            final PhylogenyNode y = active.remove(r.nextInt(active.size()));
            final PhylogenyNode parent = new PhylogenyNode();
            parent.addAsChild(x);
            parent.addAsChild(y);
            parent.setDistanceToParent(0.05 + r.nextDouble());
            active.add(parent);
        }
        final PhylogenyNode root = new PhylogenyNode();
        for (final PhylogenyNode nd : active) {
            root.addAsChild(nd);
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(root);
        phy.externalNodesHaveChanged();
        return phy;
    }

    // Newick, Nexus and NHX write the first NON-MAD confidence as a branch's support value (a joint
    // rule with Archaeopteryx.js): a MAD ancestor deviation is not support, and must not displace a
    // bootstrap value. phyloXML keeps writing every confidence with its type.
    private static boolean testMADnotWrittenAsSupport() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        final Phylogeny mad_only = factory.create("((A:1,B:1)ab:1,C:1)", new NHXParser())[0];
        final PhylogenyNode ab = mad_only.getNode("ab");
        if (ab.getBranchData().getSupportConfidence() != null) {
            return false; // no confidences at all
        }
        ab.getBranchData().addConfidence(new Confidence(0.17, PhylogenyMethods.MAD_CONFIDENCE_TYPE));
        if (ab.getBranchData().getSupportConfidence() != null) {
            return false;
        }
        if (!mad_only.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS)
                .equals("((A:1.0,B:1.0)ab:1.0,C:1.0);")) {
            return false;
        }
        if (!mad_only.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.AS_INTERNAL_NODE_NAMES)
                .equals("((A:1.0,B:1.0):1.0,C:1.0);")) {
            return false;
        }
        if (mad_only.toNewHampshireX().contains("B=")
                || mad_only.toNexus(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS).contains("0.17")) {
            return false;
        }
        if (!PhylogenyWriter.createPhylogenyWriter().toPhyloXML(mad_only, 0).toString().contains("0.17")) {
            return false; // phyloXML still carries the MAD value
        }
        for (final boolean mad_first : new boolean[] { true, false }) {
            final Phylogeny both = factory.create("((A:1,B:1)ab:1,C:1)", new NHXParser())[0];
            final Confidence mad = new Confidence(0.17, PhylogenyMethods.MAD_CONFIDENCE_TYPE);
            final Confidence bootstrap = new Confidence(88, "bootstrap");
            both.getNode("ab").getBranchData().addConfidence(mad_first ? mad : bootstrap);
            both.getNode("ab").getBranchData().addConfidence(mad_first ? bootstrap : mad);
            if (both.getNode("ab").getBranchData().getSupportConfidence() != bootstrap) {
                return false;
            }
            if (!both.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS)
                    .equals("((A:1.0,B:1.0)ab:1.0[88],C:1.0);")) {
                return false;
            }
            if (!both.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.AS_INTERNAL_NODE_NAMES)
                    .equals("((A:1.0,B:1.0)88:1.0,C:1.0);")) {
                return false;
            }
            final String nhx = both.toNewHampshireX();
            final String nexus = both.toNexus(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS);
            if (!nhx.contains("B=88") || nhx.contains("0.17") || !nexus.contains("[88]") || nexus.contains("0.17")) {
                return false;
            }
        }
        // end to end: a MAD-rooted tree without bootstrap values writes no support at all
        final Phylogeny rooted = factory.create("((A:1,B:1):1,(C:1,D:6):1)", new NHXParser())[0];
        PhylogenyMethods.madRoot(rooted);
        if (!hasConfidenceOfType(rooted, PhylogenyMethods.MAD_CONFIDENCE_TYPE)) {
            return false;
        }
        if (rooted.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS).contains("[")
                || rooted.toNewHampshireX().contains("B=")) {
            return false;
        }
        return true;
    }

    // Nor is a MAD ancestor deviation READ as a support value: getConfidenceValue, the maximum, the
    // bootstrap normalization and setConfidence all act on the first non-MAD confidence and leave MAD
    // values as they are (the desktop's support dots, colouring and scale detection read through these).
    private static boolean testMADnotReadAsSupport() throws Exception {
        final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
        final Phylogeny phy = factory.create("((A:1,B:1)ab:1,(C:1,D:1)cd:1)", new NHXParser())[0];
        final PhylogenyNode ab = phy.getNode("ab");
        final PhylogenyNode cd = phy.getNode("cd");
        final Confidence mad_ab = new Confidence(0.4, PhylogenyMethods.MAD_CONFIDENCE_TYPE);
        ab.getBranchData().addConfidence(mad_ab); // MAD only
        final Confidence mad_cd = new Confidence(0.3, PhylogenyMethods.MAD_CONFIDENCE_TYPE);
        cd.getBranchData().addConfidence(mad_cd); // MAD first, then a bootstrap value
        cd.getBranchData().addConfidence(new Confidence(80, "bootstrap"));
        if (!PhylogenyMethods.isMadConfidence(mad_ab) || PhylogenyMethods.isMadConfidence(null)
                || PhylogenyMethods.isMadConfidence(new Confidence(0.4, "bootstrap"))) {
            return false;
        }
        if ((PhylogenyMethods.getConfidenceValue(ab) != Confidence.CONFIDENCE_DEFAULT_VALUE)
                || (PhylogenyMethods.getConfidenceValue(cd) != 80)) {
            return false;
        }
        if (PhylogenyMethods.getMaximumConfidenceValue(phy) != 80) {
            return false;
        }
        PhylogenyMethods.normalizeBootstrapValues(phy, 80, 100);
        if ((PhylogenyMethods.getConfidenceValue(cd) != 100) || (mad_cd.getValue() != 0.3)
                || !PhylogenyMethods.isMadConfidence(mad_cd) || (mad_ab.getValue() != 0.4)) {
            return false; // the bootstrap value was normalized, the MAD values untouched
        }
        // setConfidence on a MAD-only branch adds a support confidence and keeps the MAD one
        PhylogenyMethods.setConfidence(ab, 55);
        if ((ab.getBranchData().getNumberOfConfidences() != 2) || (mad_ab.getValue() != 0.4)
                || !PhylogenyMethods.isMadConfidence(mad_ab) || (PhylogenyMethods.getConfidenceValue(ab) != 55)) {
            return false;
        }
        return true;
    }

    private static boolean hasZeroDistanceTipPair(final Phylogeny phy) {
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        for (int a = 0; a < tips.size(); ++a) {
            for (int b = a + 1; b < tips.size(); ++b) {
                if (PhylogenyMethods.calculateDistance(tips.get(a), tips.get(b)) <= 1e-9) {
                    return true;
                }
            }
        }
        return false;
    }

    // A random binary tree full of zero-distance tip pairs, as identical sequences produce: about half
    // of the n units are cherries of two duplicates on zero-length branches, and about a quarter of
    // the remaining branches have length zero too (so zero-distance pairs also span internal branches).
    private static Phylogeny randomZeroDistanceTree(final int n_units, final long seed) {
        return randomZeroDistanceTree(n_units, seed, 0);
    }

    // the same shape with the "zero" branches set to {@code tiny} (0, or e.g. FastTree's 5e-9)
    private static Phylogeny randomZeroDistanceTree(final int n_units, final long seed, final double tiny) {
        final java.util.Random r = new java.util.Random(seed);
        final List<PhylogenyNode> active = new ArrayList<>();
        final java.util.Set<PhylogenyNode> duplicates = new HashSet<>();
        for (int i = 0; i < n_units; ++i) {
            if (r.nextBoolean()) {
                final PhylogenyNode cherry = new PhylogenyNode();
                final PhylogenyNode a = madTestLeaf("T" + i + "a", tiny);
                final PhylogenyNode b = madTestLeaf("T" + i + "b", tiny);
                cherry.addAsChild(a);
                cherry.addAsChild(b);
                duplicates.add(a);
                duplicates.add(b);
                active.add(cherry);
            }
            else {
                active.add(madTestLeaf("T" + i, 0));
            }
        }
        while (active.size() > 2) {
            final PhylogenyNode x = active.remove(r.nextInt(active.size()));
            final PhylogenyNode y = active.remove(r.nextInt(active.size()));
            final PhylogenyNode parent = new PhylogenyNode();
            parent.addAsChild(x);
            parent.addAsChild(y);
            active.add(parent);
        }
        final PhylogenyNode root = new PhylogenyNode();
        for (final PhylogenyNode nd : active) {
            root.addAsChild(nd);
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(root);
        phy.externalNodesHaveChanged();
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(phy)) {
            if (!nd.isRoot() && !duplicates.contains(nd)) {
                nd.setDistanceToParent((r.nextInt(4) == 0) ? tiny : (0.05 + r.nextDouble()));
            }
        }
        return phy;
    }

    // Sum of squared MAD ancestor deviations of the tree's CURRENT rooting (each pair's ancestor is
    // its LCA); independent of PhylogenyMethods.madRoot's internals, so it can validate them.
    private static double madScoreSsd(final Phylogeny phy) {
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        final int n = tips.size();
        final double near_zero = madNearZero(phy);
        double ssd = 0;
        for (int a = 0; a < n; ++a) {
            final double di = distToRoot(tips.get(a));
            for (int b = a + 1; b < n; ++b) {
                final double dj = distToRoot(tips.get(b));
                final double dl = distToRoot(PhylogenyMethods.calculateLCA(tips.get(a), tips.get(b)));
                final double dij = (di - dl) + (dj - dl);
                if (dij > near_zero) {
                    final double dev = ((2.0 * (di - dl)) / dij) - 1.0;
                    ssd += dev * dev;
                }
            }
        }
        return ssd;
    }

    // madRoot's cut-off for pairs left out of the sums, computed independently of it: max(1e-9, 1e-5 x the longest
    // tip-to-tip path, found here over all tip pairs through their LCA)
    private static double madNearZero(final Phylogeny phy) {
        final List<PhylogenyNode> tips = phy.getExternalNodes();
        double diameter = 0;
        for (int a = 0; a < tips.size(); ++a) {
            final double da = distToRoot(tips.get(a));
            for (int b = a + 1; b < tips.size(); ++b) {
                final double dl = distToRoot(PhylogenyMethods.calculateLCA(tips.get(a), tips.get(b)));
                diameter = Math.max(diameter, (da - dl) + (distToRoot(tips.get(b)) - dl));
            }
        }
        return Math.max(1e-9, 1e-5 * diameter);
    }

    private static java.util.Set<String> tipNamesUnder(final PhylogenyNode node) {
        final java.util.Set<String> names = new HashSet<>();
        for (final PhylogenyNode ext : node.getAllExternalDescendants()) {
            names.add(ext.getName());
        }
        return names;
    }

    private static PhylogenyNode nodeWithTipNames(final Phylogeny phy, final java.util.Set<String> wanted) {
        for (final PhylogenyNode node : PhylogenyMethods.obtainAllNodesAsList(phy)) {
            if (tipNamesUnder(node).equals(wanted)) {
                return node;
            }
        }
        return null;
    }

    // A canonical key for the bipartition a branch induces: the sorted tip names on the side NOT
    // containing the (lexicographically) first tip, so the same edge maps to the same key regardless
    // of where the tree is rooted.
    private static String bipartitionKey(final Phylogeny phy, final java.util.Set<String> tips_under) {
        final List<String> all = new ArrayList<>();
        for (final PhylogenyNode t : phy.getExternalNodes()) {
            all.add(t.getName());
        }
        java.util.Collections.sort(all);
        final java.util.Set<String> side;
        if (tips_under.contains(all.get(0))) {
            side = new HashSet<>(all);
            side.removeAll(tips_under);
        }
        else {
            side = tips_under;
        }
        final List<String> sorted = new ArrayList<>(side);
        java.util.Collections.sort(sorted);
        return String.join(",", sorted);
    }

    // Independent O(n^3) brute force: for every branch, compute the analytic optimal root position
    // from its cross pairs, reroot a fresh copy there, and score it via LCAs. Returns the per-branch
    // minimal total ancestor deviation (ssd) keyed by bipartition (min over a bifurcating root's two
    // half-edges, like madRoot itself). Shares none of madRoot's internals, so it can validate them.
    private static java.util.Map<String, Double> bruteForceBipToSsd(final Phylogeny original) {
        final java.util.Map<String, Double> map = new java.util.HashMap<>();
        final List<PhylogenyNode> tips = original.getExternalNodes();
        final double near_zero = madNearZero(original);
        for (final PhylogenyNode c : PhylogenyMethods.obtainAllNodesAsList(original)) {
            if (c.isRoot()) {
                continue;
            }
            final double dc = distToRoot(c);
            final java.util.Set<String> sv = tipNamesUnder(c);
            double sum_inv = 0, sum_inv_sq = 0, sum_a = 0;
            for (final PhylogenyNode jn : tips) {
                if (!sv.contains(jn.getName())) {
                    continue; // j in the subtree of c
                }
                final double aj = distToRoot(jn) - dc;
                for (final PhylogenyNode in : tips) {
                    if (sv.contains(in.getName())) {
                        continue; // i outside the subtree of c
                    }
                    final double dl = distToRoot(PhylogenyMethods.calculateLCA(in, jn));
                    final double dij = (distToRoot(in) - dl) + (distToRoot(jn) - dl);
                    if (dij > near_zero) {
                        final double inv = 1.0 / dij;
                        sum_inv += inv;
                        sum_inv_sq += inv * inv;
                        sum_a += aj * inv * inv;
                    }
                }
            }
            double branch = c.getDistanceToParent();
            if (branch < 0) {
                branch = 0;
            }
            double x = (sum_inv_sq > 1e-12) ? ((sum_inv - (2.0 * sum_a)) / (2.0 * sum_inv_sq)) : 0.0;
            if (x < 0) {
                x = 0;
            }
            else if (x > branch) {
                x = branch;
            }
            final Phylogeny copy = original.copy();
            final PhylogenyNode cc = nodeWithTipNames(copy, sv);
            if ((cc == null) || cc.isRoot()) {
                continue;
            }
            copy.reRoot(cc, x);
            copy.recalculateNumberOfExternalDescendants(true);
            final double ssd = madScoreSsd(copy);
            final String key = bipartitionKey(original, sv);
            final Double prev = map.get(key);
            if ((prev == null) || (ssd < prev)) {
                map.put(key, ssd);
            }
        }
        return map;
    }

    // Roots a copy of the tree with the O(n^2) madRoot under test and checks it against the brute
    // force: same overall optimum, structurally valid result, and every internal branch annotated
    // with exactly the brute-force per-branch value (no terminal branch annotated).
    private static boolean validateMadAgainstBruteForce(final Phylogeny original) {
        final int n = original.getNumberOfExternalNodes();
        final double n_pairs = (n * (n - 1.0)) / 2.0;
        final java.util.Map<String, Double> brute = bruteForceBipToSsd(original);
        double brute_min = Double.POSITIVE_INFINITY;
        for (final double v : brute.values()) {
            brute_min = Math.min(brute_min, v);
        }
        final Phylogeny work = original.copy();
        PhylogenyMethods.madRoot(work);
        if (Math.abs(madScoreSsd(work) - brute_min) > 1e-6) {
            return false; // the chosen rooting must achieve the global minimum total deviation
        }
        if (!work.isRooted() || (work.getNumberOfExternalNodes() != n)
                || (work.getRoot().getNumberOfDescendants() < 2)) {
            return false; // structurally valid rooted tree with the same tips
        }
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(work)) {
            if (nd.isRoot()) {
                continue;
            }
            final double support = madConfidence(nd);
            if (nd.isExternal()) {
                if (!Double.isNaN(support)) {
                    return false; // terminal branches must not be annotated
                }
                continue;
            }
            if (!Double.isFinite(support)) {
                return false; // every internal branch annotated with a finite value
            }
            final Double expected = brute.get(bipartitionKey(work, tipNamesUnder(nd)));
            // support = sqrt(ssd / n_pairs)  ->  ssd = support^2 * n_pairs
            if ((expected == null) || (Math.abs((support * support * n_pairs) - expected) > 1e-6)) {
                return false;
            }
        }
        return true;
    }

    // A random tree with branch lengths; rootDegree is the number of children of the root (2 for a
    // bifurcating root, 3+ to exercise multifurcation), all other internal nodes are bifurcating.
    private static Phylogeny randomTree(final int n_tips, final long seed, final int root_degree) {
        final java.util.Random r = new java.util.Random(seed);
        final List<PhylogenyNode> active = new ArrayList<>();
        for (int i = 0; i < n_tips; ++i) {
            final PhylogenyNode leaf = new PhylogenyNode();
            leaf.setName("T" + i);
            active.add(leaf);
        }
        while (active.size() > root_degree) {
            final PhylogenyNode x = active.remove(r.nextInt(active.size()));
            final PhylogenyNode y = active.remove(r.nextInt(active.size()));
            x.setDistanceToParent(0.05 + r.nextDouble());
            y.setDistanceToParent(0.05 + r.nextDouble());
            final PhylogenyNode parent = new PhylogenyNode();
            parent.addAsChild(x);
            parent.addAsChild(y);
            active.add(parent);
        }
        final PhylogenyNode root = new PhylogenyNode();
        for (final PhylogenyNode nd : active) {
            nd.setDistanceToParent(0.05 + r.nextDouble());
            root.addAsChild(nd);
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(root);
        phy.externalNodesHaveChanged();
        return phy;
    }

    // A random ultrametric ("clock-like") tree: branch lengths are set from random node heights so
    // every tip is equidistant from the root, making many branches have near-zero ancestor deviation.
    private static Phylogeny randomClockTree(final int n_tips, final long seed) {
        final java.util.Random r = new java.util.Random(seed);
        final List<PhylogenyNode> active = new ArrayList<>();
        for (int i = 0; i < n_tips; ++i) {
            final PhylogenyNode leaf = new PhylogenyNode();
            leaf.setName("T" + i);
            active.add(leaf);
        }
        while (active.size() > 2) {
            final PhylogenyNode x = active.remove(r.nextInt(active.size()));
            final PhylogenyNode y = active.remove(r.nextInt(active.size()));
            final PhylogenyNode parent = new PhylogenyNode();
            parent.addAsChild(x);
            parent.addAsChild(y);
            active.add(parent);
        }
        final PhylogenyNode root = new PhylogenyNode();
        for (final PhylogenyNode nd : active) {
            root.addAsChild(nd);
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(root);
        phy.externalNodesHaveChanged();
        final java.util.Map<Long, Double> height = new java.util.HashMap<>();
        for (final PhylogenyNodeIterator it = phy.iteratorPostorder(); it.hasNext(); ) {
            final PhylogenyNode nd = it.next();
            if (nd.isExternal()) {
                height.put(nd.getId(), 0.0);
            }
            else {
                double max_child = 0;
                for (final PhylogenyNode ch : nd.getDescendants()) {
                    max_child = Math.max(max_child, height.get(ch.getId()));
                }
                height.put(nd.getId(), max_child + 0.1 + r.nextDouble());
            }
        }
        for (final PhylogenyNode nd : PhylogenyMethods.obtainAllNodesAsList(phy)) {
            if (!nd.isRoot()) {
                nd.setDistanceToParent(height.get(nd.getParent().getId()) - height.get(nd.getId()));
            }
        }
        return phy;
    }

    private static PhylogenyNode madTestLeaf(final String name, final double dist) {
        final PhylogenyNode leaf = new PhylogenyNode();
        leaf.setName(name);
        leaf.setDistanceToParent(dist);
        return leaf;
    }

    // A random tree with internal polytomies (each internal node joins 2-4 nodes), to exercise the
    // multifurcation handling in the rerooting DP.
    private static Phylogeny randomMultifurcatingTree(final int n_tips, final long seed) {
        final java.util.Random r = new java.util.Random(seed);
        final List<PhylogenyNode> active = new ArrayList<>();
        for (int i = 0; i < n_tips; ++i) {
            final PhylogenyNode leaf = new PhylogenyNode();
            leaf.setName("T" + i);
            active.add(leaf);
        }
        while (active.size() > 1) {
            final int k = Math.min(2 + r.nextInt(3), active.size()); // join 2-4 nodes
            final PhylogenyNode parent = new PhylogenyNode();
            for (int i = 0; i < k; ++i) {
                final PhylogenyNode x = active.remove(r.nextInt(active.size()));
                x.setDistanceToParent(0.05 + r.nextDouble());
                parent.addAsChild(x);
            }
            active.add(parent);
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(active.get(0));
        phy.externalNodesHaveChanged();
        return phy;
    }

    // A star tree: every tip hangs directly off the root, so every branch is a pendant branch.
    private static Phylogeny starTree(final int n_tips, final long seed) {
        final java.util.Random r = new java.util.Random(seed);
        final PhylogenyNode root = new PhylogenyNode();
        for (int i = 0; i < n_tips; ++i) {
            root.addAsChild(madTestLeaf("T" + i, 0.05 + r.nextDouble()));
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(root);
        phy.externalNodesHaveChanged();
        return phy;
    }

    // A caterpillar (fully unbalanced ladder) tree: deepest possible nesting for a given size.
    private static Phylogeny caterpillarTree(final int n_tips, final long seed) {
        final java.util.Random r = new java.util.Random(seed);
        PhylogenyNode current = new PhylogenyNode();
        current.addAsChild(madTestLeaf("T0", 0.05 + r.nextDouble()));
        current.addAsChild(madTestLeaf("T1", 0.05 + r.nextDouble()));
        for (int i = 2; i < n_tips; ++i) {
            current.setDistanceToParent(0.05 + r.nextDouble());
            final PhylogenyNode next = new PhylogenyNode();
            next.addAsChild(current);
            next.addAsChild(madTestLeaf("T" + i, 0.05 + r.nextDouble()));
            current = next;
        }
        final Phylogeny phy = new Phylogeny();
        phy.setRoot(current);
        phy.externalNodesHaveChanged();
        return phy;
    }

    private static boolean testMsaQualityMethod() {
        try {
            final MolecularSequence s0 = BasicSequence.createAaSequence("a", "ABAXEFGHIJJE-");
            final MolecularSequence s1 = BasicSequence.createAaSequence("b", "ABBXEFGHIJJBB");
            final MolecularSequence s2 = BasicSequence.createAaSequence("c", "AXCXEFGHIJJ--");
            final MolecularSequence s3 = BasicSequence.createAaSequence("d", "AXDDEFGHIJ---");
            final List<MolecularSequence> l = new ArrayList<>();
            l.add(s0);
            l.add(s1);
            l.add(s2);
            l.add(s3);
            final Msa msa = BasicMsa.createInstance(l);
            if (!isEqual(1, MsaMethods.calculateIdentityRatio(msa, 0))) {
                return false;
            }
            if (!isEqual(0.5, MsaMethods.calculateIdentityRatio(msa, 1))) {
                return false;
            }
            if (!isEqual(0.25, MsaMethods.calculateIdentityRatio(msa, 2))) {
                return false;
            }
            if (!isEqual(0.75, MsaMethods.calculateIdentityRatio(msa, 3))) {
                return false;
            }
            if (!isEqual(0.75, MsaMethods.calculateIdentityRatio(msa, 10))) {
                return false;
            }
            if (!isEqual(0.25, MsaMethods.calculateIdentityRatio(msa, 11))) {
                return false;
            }
            if (!isEqual(0.25, MsaMethods.calculateIdentityRatio(msa, 12))) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testMsaEntropy() {
        try {
            final MolecularSequence s0 = BasicSequence.createAaSequence("a", "AAAAAAA");
            final MolecularSequence s1 = BasicSequence.createAaSequence("b", "AAAIACC");
            final MolecularSequence s2 = BasicSequence.createAaSequence("c", "AAIIIIF");
            final MolecularSequence s3 = BasicSequence.createAaSequence("d", "AIIIVVW");
            final List<MolecularSequence> l = new ArrayList<>();
            l.add(s0);
            l.add(s1);
            l.add(s2);
            l.add(s3);
            final Msa msa = BasicMsa.createInstance(l);
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 0), 0.0)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 1), 0.4056390622295664)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 2), 0.5)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 3), 0.4056390622295664)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 4), 0.75)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 5), 1.0)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa, 6), 1.0)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(6, msa, 0), 0.0)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(6, msa, 6), 0.5)) {
                return false;
            }
            final List<MolecularSequence> l2 = new ArrayList<>();
            l2.add(BasicSequence.createAaSequence("1", "AAAAAAA"));
            l2.add(BasicSequence.createAaSequence("2", "AAAIACC"));
            l2.add(BasicSequence.createAaSequence("3", "AAIIIIF"));
            l2.add(BasicSequence.createAaSequence("4", "AIIIVVW"));
            l2.add(BasicSequence.createAaSequence("5", "AAAAAAA"));
            l2.add(BasicSequence.createAaSequence("6", "AAAIACC"));
            l2.add(BasicSequence.createAaSequence("7", "AAIIIIF"));
            l2.add(BasicSequence.createAaSequence("8", "AIIIVVW"));
            l2.add(BasicSequence.createAaSequence("9", "AAAAAAA"));
            l2.add(BasicSequence.createAaSequence("10", "AAAIACC"));
            l2.add(BasicSequence.createAaSequence("11", "AAIIIIF"));
            l2.add(BasicSequence.createAaSequence("12", "AIIIVVW"));
            l2.add(BasicSequence.createAaSequence("13", "AAIIIIF"));
            l2.add(BasicSequence.createAaSequence("14", "AIIIVVW"));
            l2.add(BasicSequence.createAaSequence("15", "AAAAAAA"));
            l2.add(BasicSequence.createAaSequence("16", "AAAIACC"));
            l2.add(BasicSequence.createAaSequence("17", "AAIIIIF"));
            l2.add(BasicSequence.createAaSequence("18", "AIIIVVW"));
            l2.add(BasicSequence.createAaSequence("19", "AAAAAAA"));
            l2.add(BasicSequence.createAaSequence("20", "AAAIACC"));
            l2.add(BasicSequence.createAaSequence("21", "AAIIIIF"));
            l2.add(BasicSequence.createAaSequence("22", "AIIIVVW"));
            final Msa msa2 = BasicMsa.createInstance(l2);
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa2, 0), 0.0)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa2, 1), 0.19559578920862816)) {
                return false;
            }
            if (!isEqual(MsaMethods.calcNormalizedShannonsEntropy(20, msa2, 2), 0.22999693415835576)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testDeleteableMsa() {
        try {
            final MolecularSequence s0 = BasicSequence.createAaSequence("a", "AAAA");
            final MolecularSequence s1 = BasicSequence.createAaSequence("b", "BAAA");
            final MolecularSequence s2 = BasicSequence.createAaSequence("c", "CAAA");
            final MolecularSequence s3 = BasicSequence.createAaSequence("d", "DAAA");
            final MolecularSequence s4 = BasicSequence.createAaSequence("e", "EAAA");
            final MolecularSequence s5 = BasicSequence.createAaSequence("f", "FAAA");
            final List<MolecularSequence> l0 = new ArrayList<>();
            l0.add(s0);
            l0.add(s1);
            l0.add(s2);
            l0.add(s3);
            l0.add(s4);
            l0.add(s5);
            final DeleteableMsa dmsa0 = DeleteableMsa.createInstance(l0);
            dmsa0.deleteRow("b", false);
            if (!dmsa0.getIdentifier(1).equals("c")) {
                return false;
            }
            dmsa0.deleteRow("e", false);
            dmsa0.deleteRow("a", false);
            dmsa0.deleteRow("f", false);
            if (dmsa0.getLength() != 4) {
                return false;
            }
            if (dmsa0.getNumberOfSequences() != 2) {
                return false;
            }
            if (!dmsa0.getIdentifier(0).equals("c")) {
                return false;
            }
            if (!dmsa0.getIdentifier(1).equals("d")) {
                return false;
            }
            if (dmsa0.getResidueAt(0, 0) != 'C') {
                return false;
            }
            if (!dmsa0.getSequenceAsString(0).toString().equals("CAAA")) {
                return false;
            }
            if (dmsa0.getColumnAt(0).size() != 2) {
                return false;
            }
            dmsa0.deleteRow("c", false);
            dmsa0.deleteRow("d", false);
            if (dmsa0.getNumberOfSequences() != 0) {
                return false;
            }
            //
            final MolecularSequence s_0 = BasicSequence.createAaSequence("a", "--A---B-C--X----");
            final MolecularSequence s_1 = BasicSequence.createAaSequence("b", "--B-----C-------");
            final MolecularSequence s_2 = BasicSequence.createAaSequence("c", "--C--AB-C------Z");
            final MolecularSequence s_3 = BasicSequence.createAaSequence("d", "--D--AA-C-------");
            final MolecularSequence s_4 = BasicSequence.createAaSequence("e", "--E--AA-C-------");
            final MolecularSequence s_5 = BasicSequence.createAaSequence("f", "--F--AB-CD--Y---");
            final List<MolecularSequence> l1 = new ArrayList<>();
            l1.add(s_0);
            l1.add(s_1);
            l1.add(s_2);
            l1.add(s_3);
            l1.add(s_4);
            l1.add(s_5);
            final DeleteableMsa dmsa1 = DeleteableMsa.createInstance(l1);
            dmsa1.deleteGapOnlyColumns();
            dmsa1.deleteRow("a", false);
            dmsa1.deleteRow("f", false);
            dmsa1.deleteRow("d", false);
            dmsa1.deleteGapOnlyColumns();
            if (!dmsa1.getSequenceAsString(0).toString().equals("B--C-")) {
                return false;
            }
            if (!dmsa1.getSequenceAsString(1).toString().equals("CABCZ")) {
                return false;
            }
            if (!dmsa1.getSequenceAsString(2).toString().equals("EAAC-")) {
                return false;
            }
            dmsa1.deleteRow("c", false);
            dmsa1.deleteGapOnlyColumns();
            final Writer w0 = new StringWriter();
            dmsa1.write(w0, MSA_FORMAT.FASTA);
            final Writer w1 = new StringWriter();
            dmsa1.write(w1, MSA_FORMAT.PHYLIP);
            if (!dmsa1.getSequenceAsString(0).toString().equals("B--C")) {
                return false;
            }
            if (!dmsa1.getSequenceAsString(1).toString().equals("EAAC")) {
                return false;
            }
            final MolecularSequence s__0 = BasicSequence.createAaSequence("a", "A------");
            final MolecularSequence s__1 = BasicSequence.createAaSequence("b", "BB-----");
            final MolecularSequence s__2 = BasicSequence.createAaSequence("c", "CCC----");
            final MolecularSequence s__3 = BasicSequence.createAaSequence("d", "DDDD---");
            final MolecularSequence s__4 = BasicSequence.createAaSequence("e", "EEEEE--");
            final MolecularSequence s__5 = BasicSequence.createAaSequence("f", "FFFFFF-");
            final List<MolecularSequence> l2 = new ArrayList<>();
            l2.add(s__0);
            l2.add(s__1);
            l2.add(s__2);
            l2.add(s__3);
            l2.add(s__4);
            l2.add(s__5);
            final DeleteableMsa dmsa2 = DeleteableMsa.createInstance(l2);
            dmsa2.deleteGapColumns(0.5);
            if (!dmsa2.getSequenceAsString(0).toString().equals("A---")) {
                return false;
            }
            if (!dmsa2.getSequenceAsString(1).toString().equals("BB--")) {
                return false;
            }
            if (!dmsa2.getSequenceAsString(2).toString().equals("CCC-")) {
                return false;
            }
            dmsa2.deleteGapColumns(0.2);
            if (!dmsa2.getSequenceAsString(0).toString().equals("A-")) {
                return false;
            }
            if (!dmsa2.getSequenceAsString(1).toString().equals("BB")) {
                return false;
            }
            if (!dmsa2.getSequenceAsString(2).toString().equals("CC")) {
                return false;
            }
            dmsa2.deleteGapColumns(0);
            dmsa2.deleteRow("a", false);
            dmsa2.deleteRow("b", false);
            dmsa2.deleteRow("f", false);
            dmsa2.deleteRow("e", false);
            dmsa2.setIdentifier(0, "new_c");
            dmsa2.setIdentifier(1, "new_d");
            dmsa2.setResidueAt(0, 0, 'x');
            final MolecularSequence s = dmsa2.deleteRow("new_d", true);
            if (!s.getMolecularSequenceAsString().equals("D")) {
                return false;
            }
            final Writer w = new StringWriter();
            dmsa2.write(w, MSA_FORMAT.PHYLIP);
            final String phylip = w.toString();
            if (!phylip.equals("1 1" + ForesterUtil.LINE_SEPARATOR + "new_c x" + ForesterUtil.LINE_SEPARATOR)) {
                System.out.println(phylip);
                return false;
            }
            final Writer w2 = new StringWriter();
            dmsa2.write(w2, MSA_FORMAT.FASTA);
            final String fasta = w2.toString();
            if (!fasta.equals(">new_c" + ForesterUtil.LINE_SEPARATOR + "x" + ForesterUtil.LINE_SEPARATOR)) {
                System.out.println(fasta);
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNextNodeWithCollapsing() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            PhylogenyNode n;
            List<PhylogenyNode> ext = new ArrayList<>();
            final StringBuffer sb0 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h))fgh)cdefgh)abcdefgh");
            final Phylogeny t0 = factory.create(sb0.toString(), new NHXParser())[0];
            t0.getNode("cd").setCollapse(true);
            t0.getNode("cde").setCollapse(true);
            n = t0.getFirstExternalNode();
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("cde")) {
                return false;
            }
            if (!ext.get(3).getName().equals("f")) {
                return false;
            }
            if (!ext.get(4).getName().equals("g")) {
                return false;
            }
            if (!ext.get(5).getName().equals("h")) {
                return false;
            }
            ext.clear();
            final StringBuffer sb1 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h))fgh)cdefgh)abcdefgh");
            final Phylogeny t1 = factory.create(sb1.toString(), new NHXParser())[0];
            t1.getNode("ab").setCollapse(true);
            t1.getNode("cd").setCollapse(true);
            t1.getNode("cde").setCollapse(true);
            n = t1.getNode("ab");
            ext = new ArrayList<>();
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("cde")) {
                return false;
            }
            if (!ext.get(2).getName().equals("f")) {
                return false;
            }
            if (!ext.get(3).getName().equals("g")) {
                return false;
            }
            if (!ext.get(4).getName().equals("h")) {
                return false;
            }
            ext.clear();
            final StringBuffer sb2 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t2 = factory.create(sb2.toString(), new NHXParser())[0];
            t2.getNode("ab").setCollapse(true);
            t2.getNode("cd").setCollapse(true);
            t2.getNode("cde").setCollapse(true);
            t2.getNode("c").setCollapse(true);
            t2.getNode("d").setCollapse(true);
            t2.getNode("e").setCollapse(true);
            t2.getNode("gh").setCollapse(true);
            n = t2.getNode("ab");
            ext = new ArrayList<>();
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("cde")) {
                return false;
            }
            if (!ext.get(2).getName().equals("f")) {
                return false;
            }
            if (!ext.get(3).getName().equals("gh")) {
                return false;
            }
            ext.clear();
            final StringBuffer sb3 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t3 = factory.create(sb3.toString(), new NHXParser())[0];
            t3.getNode("ab").setCollapse(true);
            t3.getNode("cd").setCollapse(true);
            t3.getNode("cde").setCollapse(true);
            t3.getNode("c").setCollapse(true);
            t3.getNode("d").setCollapse(true);
            t3.getNode("e").setCollapse(true);
            t3.getNode("gh").setCollapse(true);
            t3.getNode("fgh").setCollapse(true);
            n = t3.getNode("ab");
            ext = new ArrayList<>();
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("cde")) {
                return false;
            }
            if (!ext.get(2).getName().equals("fgh")) {
                return false;
            }
            ext.clear();
            final StringBuffer sb4 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t4 = factory.create(sb4.toString(), new NHXParser())[0];
            t4.getNode("ab").setCollapse(true);
            t4.getNode("cd").setCollapse(true);
            t4.getNode("cde").setCollapse(true);
            t4.getNode("c").setCollapse(true);
            t4.getNode("d").setCollapse(true);
            t4.getNode("e").setCollapse(true);
            t4.getNode("gh").setCollapse(true);
            t4.getNode("fgh").setCollapse(true);
            t4.getNode("abcdefgh").setCollapse(true);
            n = t4.getNode("abcdefgh");
            if (n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes() != null) {
                return false;
            }
            final StringBuffer sb5 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h))fgh)cdefgh)abcdefgh");
            final Phylogeny t5 = factory.create(sb5.toString(), new NHXParser())[0];
            ext.clear();
            n = t5.getFirstExternalNode();
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 8) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("c")) {
                return false;
            }
            if (!ext.get(3).getName().equals("d")) {
                return false;
            }
            if (!ext.get(4).getName().equals("e")) {
                return false;
            }
            if (!ext.get(5).getName().equals("f")) {
                return false;
            }
            if (!ext.get(6).getName().equals("g")) {
                return false;
            }
            if (!ext.get(7).getName().equals("h")) {
                return false;
            }
            final StringBuffer sb6 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h))fgh)cdefgh)abcdefgh");
            final Phylogeny t6 = factory.create(sb6.toString(), new NHXParser())[0];
            ext.clear();
            t6.getNode("ab").setCollapse(true);
            n = t6.getNode("ab");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 7) {
                return false;
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("c")) {
                return false;
            }
            if (!ext.get(2).getName().equals("d")) {
                return false;
            }
            if (!ext.get(3).getName().equals("e")) {
                return false;
            }
            if (!ext.get(4).getName().equals("f")) {
                return false;
            }
            if (!ext.get(5).getName().equals("g")) {
                return false;
            }
            if (!ext.get(6).getName().equals("h")) {
                return false;
            }
            final StringBuffer sb7 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h))fgh)cdefgh)abcdefgh");
            final Phylogeny t7 = factory.create(sb7.toString(), new NHXParser())[0];
            ext.clear();
            t7.getNode("cd").setCollapse(true);
            n = t7.getNode("a");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 7) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("cd")) {
                return false;
            }
            if (!ext.get(3).getName().equals("e")) {
                return false;
            }
            if (!ext.get(4).getName().equals("f")) {
                return false;
            }
            if (!ext.get(5).getName().equals("g")) {
                return false;
            }
            if (!ext.get(6).getName().equals("h")) {
                return false;
            }
            final StringBuffer sb8 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h))fgh)cdefgh)abcdefgh");
            final Phylogeny t8 = factory.create(sb8.toString(), new NHXParser())[0];
            ext.clear();
            t8.getNode("cd").setCollapse(true);
            t8.getNode("c").setCollapse(true);
            t8.getNode("d").setCollapse(true);
            n = t8.getNode("a");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 7) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("cd")) {
                System.out.println("2 fail");
                return false;
            }
            if (!ext.get(3).getName().equals("e")) {
                return false;
            }
            if (!ext.get(4).getName().equals("f")) {
                return false;
            }
            if (!ext.get(5).getName().equals("g")) {
                return false;
            }
            if (!ext.get(6).getName().equals("h")) {
                return false;
            }
            final StringBuffer sb9 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t9 = factory.create(sb9.toString(), new NHXParser())[0];
            ext.clear();
            t9.getNode("gh").setCollapse(true);
            n = t9.getNode("a");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 7) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("c")) {
                return false;
            }
            if (!ext.get(3).getName().equals("d")) {
                return false;
            }
            if (!ext.get(4).getName().equals("e")) {
                return false;
            }
            if (!ext.get(5).getName().equals("f")) {
                return false;
            }
            if (!ext.get(6).getName().equals("gh")) {
                return false;
            }
            final StringBuffer sb10 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t10 = factory.create(sb10.toString(), new NHXParser())[0];
            ext.clear();
            t10.getNode("gh").setCollapse(true);
            t10.getNode("g").setCollapse(true);
            t10.getNode("h").setCollapse(true);
            n = t10.getNode("a");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 7) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("c")) {
                return false;
            }
            if (!ext.get(3).getName().equals("d")) {
                return false;
            }
            if (!ext.get(4).getName().equals("e")) {
                return false;
            }
            if (!ext.get(5).getName().equals("f")) {
                return false;
            }
            if (!ext.get(6).getName().equals("gh")) {
                return false;
            }
            final StringBuffer sb11 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t11 = factory.create(sb11.toString(), new NHXParser())[0];
            ext.clear();
            t11.getNode("gh").setCollapse(true);
            t11.getNode("fgh").setCollapse(true);
            n = t11.getNode("a");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 6) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("c")) {
                return false;
            }
            if (!ext.get(3).getName().equals("d")) {
                return false;
            }
            if (!ext.get(4).getName().equals("e")) {
                return false;
            }
            if (!ext.get(5).getName().equals("fgh")) {
                return false;
            }
            final StringBuffer sb12 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t12 = factory.create(sb12.toString(), new NHXParser())[0];
            ext.clear();
            t12.getNode("gh").setCollapse(true);
            t12.getNode("fgh").setCollapse(true);
            t12.getNode("g").setCollapse(true);
            t12.getNode("h").setCollapse(true);
            t12.getNode("f").setCollapse(true);
            n = t12.getNode("a");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 6) {
                return false;
            }
            if (!ext.get(0).getName().equals("a")) {
                return false;
            }
            if (!ext.get(1).getName().equals("b")) {
                return false;
            }
            if (!ext.get(2).getName().equals("c")) {
                return false;
            }
            if (!ext.get(3).getName().equals("d")) {
                return false;
            }
            if (!ext.get(4).getName().equals("e")) {
                return false;
            }
            if (!ext.get(5).getName().equals("fgh")) {
                return false;
            }
            final StringBuffer sb13 = new StringBuffer("((a,b)ab,(((c,d)cd,e)cde,(f,(g,h)gh)fgh)cdefgh)abcdefgh");
            final Phylogeny t13 = factory.create(sb13.toString(), new NHXParser())[0];
            ext.clear();
            t13.getNode("ab").setCollapse(true);
            t13.getNode("b").setCollapse(true);
            t13.getNode("fgh").setCollapse(true);
            t13.getNode("gh").setCollapse(true);
            n = t13.getNode("ab");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 5) {
                return false;
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("c")) {
                return false;
            }
            if (!ext.get(2).getName().equals("d")) {
                return false;
            }
            if (!ext.get(3).getName().equals("e")) {
                return false;
            }
            if (!ext.get(4).getName().equals("fgh")) {
                return false;
            }
            final StringBuffer sb14 = new StringBuffer("((a,b,0)ab,(((c,d)cd,e)cde,(f,(g,h,1,2)gh,0)fgh)cdefgh)abcdefgh");
            final Phylogeny t14 = factory.create(sb14.toString(), new NHXParser())[0];
            ext.clear();
            t14.getNode("ab").setCollapse(true);
            t14.getNode("a").setCollapse(true);
            t14.getNode("fgh").setCollapse(true);
            t14.getNode("gh").setCollapse(true);
            n = t14.getNode("ab");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 5) {
                return false;
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("c")) {
                return false;
            }
            if (!ext.get(2).getName().equals("d")) {
                return false;
            }
            if (!ext.get(3).getName().equals("e")) {
                return false;
            }
            if (!ext.get(4).getName().equals("fgh")) {
                return false;
            }
            final StringBuffer sb15 = new StringBuffer("((a,b,0)ab,(((c,d)cd,e)cde,x,(f,(g,h,1,2)gh,0)fgh)cdefgh)abcdefgh");
            final Phylogeny t15 = factory.create(sb15.toString(), new NHXParser())[0];
            ext.clear();
            t15.getNode("ab").setCollapse(true);
            t15.getNode("a").setCollapse(true);
            t15.getNode("fgh").setCollapse(true);
            t15.getNode("gh").setCollapse(true);
            n = t15.getNode("ab");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 6) {
                return false;
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("c")) {
                return false;
            }
            if (!ext.get(2).getName().equals("d")) {
                return false;
            }
            if (!ext.get(3).getName().equals("e")) {
                return false;
            }
            if (!ext.get(4).getName().equals("x")) {
                return false;
            }
            if (!ext.get(5).getName().equals("fgh")) {
                return false;
            }
            //
            final StringBuffer sb16 = new StringBuffer("((a,b,0)ab,(((c,d)cd,e)cde,x,(f,(g,h,1,2)gh,0)fgh)cdefgh)abcdefgh");
            final Phylogeny t16 = factory.create(sb16.toString(), new NHXParser())[0];
            ext.clear();
            t16.getNode("ab").setCollapse(true);
            t16.getNode("a").setCollapse(true);
            t16.getNode("fgh").setCollapse(true);
            t16.getNode("gh").setCollapse(true);
            t16.getNode("cd").setCollapse(true);
            t16.getNode("cde").setCollapse(true);
            t16.getNode("d").setCollapse(true);
            t16.getNode("x").setCollapse(true);
            n = t16.getNode("ab");
            while (n != null) {
                ext.add(n);
                n = n.getNextExternalNodeWhileTakingIntoAccountCollapsedNodes();
            }
            if (ext.size() != 4) {
                return false;
            }
            if (!ext.get(0).getName().equals("ab")) {
                return false;
            }
            if (!ext.get(1).getName().equals("cde")) {
                return false;
            }
            if (!ext.get(2).getName().equals("x")) {
                return false;
            }
            if (!ext.get(3).getName().equals("fgh")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNexusCharactersParsing() {
        try {
            final NexusCharactersParser parser = new NexusCharactersParser();
            parser.setSource(new File(Test.PATH_TO_TEST_DATA + "nexus_test_7.nex"));
            parser.parse();
            String[] labels = parser.getCharStateLabels();
            if (labels.length != 7) {
                return false;
            }
            if (!labels[0].equals("14-3-3")) {
                return false;
            }
            if (!labels[1].equals("2-Hacid_dh")) {
                return false;
            }
            if (!labels[2].equals("2-Hacid_dh_C")) {
                return false;
            }
            if (!labels[3].equals("2-oxoacid_dh")) {
                return false;
            }
            if (!labels[4].equals("2OG-FeII_Oxy")) {
                return false;
            }
            if (!labels[5].equals("3-HAO")) {
                return false;
            }
            if (!labels[6].equals("3_5_exonuc")) {
                return false;
            }
            parser.setSource(new File(Test.PATH_TO_TEST_DATA + "nexus_test_8.nex"));
            parser.parse();
            labels = parser.getCharStateLabels();
            if (labels.length != 7) {
                return false;
            }
            if (!labels[0].equals("14-3-3")) {
                return false;
            }
            if (!labels[1].equals("2-Hacid_dh")) {
                return false;
            }
            if (!labels[2].equals("2-Hacid_dh_C")) {
                return false;
            }
            if (!labels[3].equals("2-oxoacid_dh")) {
                return false;
            }
            if (!labels[4].equals("2OG-FeII_Oxy")) {
                return false;
            }
            if (!labels[5].equals("3-HAO")) {
                return false;
            }
            if (!labels[6].equals("3_5_exonuc")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNexusMatrixParsing() {
        try {
            final NexusBinaryStatesMatrixParser parser = new NexusBinaryStatesMatrixParser();
            parser.setSource(new File(Test.PATH_TO_TEST_DATA + "nexus_test_9.nex"));
            parser.parse();
            final CharacterStateMatrix<BinaryStates> m = parser.getMatrix();
            if (m.getNumberOfCharacters() != 9) {
                return false;
            }
            if (m.getNumberOfIdentifiers() != 5) {
                return false;
            }
            if (m.getState(0, 0) != BinaryStates.PRESENT) {
                return false;
            }
            if (m.getState(0, 1) != BinaryStates.ABSENT) {
                return false;
            }
            if (m.getState(1, 0) != BinaryStates.PRESENT) {
                return false;
            }
            if (m.getState(2, 0) != BinaryStates.ABSENT) {
                return false;
            }
            if (m.getState(4, 8) != BinaryStates.PRESENT) {
                return false;
            }
            if (!m.getIdentifier(0).equals("MOUSE")) {
                return false;
            }
            if (!m.getIdentifier(4).equals("ARATH")) {
                return false;
            }
            //            if ( labels.length != 7 ) {
            //                return false;
            //            }
            //            if ( !labels[ 0 ].equals( "14-3-3" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 1 ].equals( "2-Hacid_dh" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 2 ].equals( "2-Hacid_dh_C" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 3 ].equals( "2-oxoacid_dh" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 4 ].equals( "2OG-FeII_Oxy" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 5 ].equals( "3-HAO" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 6 ].equals( "3_5_exonuc" ) ) {
            //                return false;
            //            }
            //            parser.setSource( new File( Test.PATH_TO_TEST_DATA + "nexus_test_8.nex" ) );
            //            parser.parse();
            //            labels = parser.getCharStateLabels();
            //            if ( labels.length != 7 ) {
            //                return false;
            //            }
            //            if ( !labels[ 0 ].equals( "14-3-3" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 1 ].equals( "2-Hacid_dh" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 2 ].equals( "2-Hacid_dh_C" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 3 ].equals( "2-oxoacid_dh" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 4 ].equals( "2OG-FeII_Oxy" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 5 ].equals( "3-HAO" ) ) {
            //                return false;
            //            }
            //            if ( !labels[ 6 ].equals( "3_5_exonuc" ) ) {
            //                return false;
            //            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    // Spec-compliance of every Nexus WRITER (Maddison et al. 1997) -- pinned because the mistakes only
    // surface against spec-STRICT readers (jebl, and through it AliView; PAUP; MrBayes), never against the
    // lenient parsers used in-house. The two rules guarded here: (a) a Nexus file MUST begin with "#NEXUS";
    // (b) NTax in a CHARACTERS block's Dimensions is illegal without NEWTAXA (the taxa come from the TAXA
    // block) -- NTax belongs in the TAXA block, or in a DATA block, where NEWTAXA is implied. Rule (b) is
    // exactly the bug found in Archaeopteryx.js's Nexus export (AliView refused its files); the writers here
    // are clean, and this keeps them that way when an alignment-carrying Nexus export is added to Aptx.
    /**
     * What the phyloXML writer stamps at the top of every file it produces. The NAMESPACE is written and must not
     * change -- it is an opaque identifier in every phyloXML file in existence. The xsi:schemaLocation HINT is
     * deliberately NOT written: it pointed at phyloxml.org, a domain that lapsed and is now held by someone else,
     * so a tool honouring the hint would fetch whatever that party serves. Nothing here needed it -- the
     * validating parser pins the schema from the copy bundled in the jar -- and a file that still CARRIES the old
     * hint must keep parsing, since every phyloXML file written before 2026-09-10 has one.
     */
    private static boolean testPhyloXmlNamespaceHeader() {
        try {
            final Phylogeny p = Phylogeny.createInstanceFromNhxString("((A:0.1,B:0.1):0.1,C:0.2);");
            final String out = p.toPhyloXML(0);
            if (!out.contains("xmlns=\"" + ForesterConstants.PHYLO_XML_LOCATION + "\"")) {
                System.out.println("the phyloXML namespace must be written; got: " + out.split("\n")[1]);
                return false;
            }
            if (out.contains("schemaLocation")) {
                System.out.println("the schemaLocation hint must NOT be written (it points at a lapsed domain); got: "
                        + out.split("\n")[1]);
                return false;
            }
            // dropping the hint must not break our OWN validating read of what we write
            final Phylogeny[] back = ParserBasedPhylogenyFactory.getInstance()
                    .create(new StringBuffer(out), PhyloXmlParser.createPhyloXmlParserXsdValidating());
            if ((back.length != 1) || (back[0].getNumberOfExternalNodes() != 3)) {
                System.out.println("a written phyloXML file must re-read under the XSD-validating parser");
                return false;
            }
            // and a file that DOES carry the old hint must still be accepted (every pre-2026-09-10 file has one)
            final String legacy = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
                    + "<phyloxml xmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\" "
                    + "xsi:schemaLocation=\"http://www.phyloxml.org http://www.phyloxml.org/1.20/phyloxml.xsd\" "
                    + "xmlns=\"http://www.phyloxml.org\">"
                    + "<phylogeny rooted=\"true\"><clade><clade><name>A</name></clade>"
                    + "<clade><name>B</name></clade></clade></phylogeny></phyloxml>";
            final Phylogeny[] old = ParserBasedPhylogenyFactory.getInstance()
                    .create(new StringBuffer(legacy), PhyloXmlParser.createPhyloXmlParserXsdValidating());
            if ((old.length != 1) || (old[0].getNumberOfExternalNodes() != 2)) {
                System.out.println("a file carrying the legacy schemaLocation hint must still parse");
                return false;
            }
        }
        catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNexusExportSpecCompliance() {
        try {
            // (1) the MSA writer (used by the rid + msa_compactor CLI tools): whole-file output, so it must
            // carry the #NEXUS header, and it uses a DATA block (NTax legal there).
            final List<MolecularSequence> seqs = new ArrayList<>();
            seqs.add(BasicSequence.createDnaSequence("seq_1", "ACGTACGTAC"));
            seqs.add(BasicSequence.createDnaSequence("seq_2", "ACGTACGTAA"));
            final Msa msa = BasicMsa.createInstance(seqs);
            final StringWriter msa_w = new StringWriter();
            msa.write(msa_w, MSA_FORMAT.NEXUS);
            final String msa_nexus = msa_w.toString();
            if (!msa_nexus.startsWith(NexusConstants.NEXUS)) {
                System.out.println("MSA Nexus output must begin with the #NEXUS header line");
                return false;
            }
            if (!msa_nexus.contains("Begin Data;")) {
                System.out.println("MSA Nexus output must use a Data block (NTax is legal only there)");
                return false;
            }
            if (violatesCharactersBlockNTaxRule(msa_nexus)) {
                System.out.println("MSA Nexus output carries NTax in a CHARACTERS block");
                return false;
            }
            // (2) the binary-characters CHARACTERS block (evoinference/surfacing): NChar ONLY, never NTax.
            final BasicCharacterStateMatrix<BinaryStates> m = new BasicCharacterStateMatrix<BinaryStates>(2, 2);
            m.setIdentifier(0, "fish");
            m.setIdentifier(1, "frog");
            m.setCharacter(0, "bcl");
            m.setCharacter(1, "tir");
            m.setState(0, 0, BinaryStates.PRESENT);
            m.setState(0, 1, BinaryStates.ABSENT);
            m.setState(1, 0, BinaryStates.ABSENT);
            m.setState(1, 1, BinaryStates.PRESENT);
            final StringWriter chars_w = new StringWriter();
            m.writeNexusBinaryChractersBlock(chars_w);
            final String chars_block = chars_w.toString();
            if (!chars_block.contains(NexusConstants.BEGIN_CHARACTERS)) {
                System.out.println("expected a Characters block");
                return false;
            }
            if (violatesCharactersBlockNTaxRule(chars_block)) {
                System.out.println("the binary-characters CHARACTERS block must not carry NTax (illegal without NEWTAXA)");
                return false;
            }
            // (3) the tree writer: header present, NTax confined to the TAXA block.
            final Phylogeny phy = ParserBasedPhylogenyFactory.getInstance()
                    .create("((a:1,b:1):1,c:2);", new NHXParser())[0];
            final String tree_nexus = new PhylogenyWriter()
                    .toNexus(phy, NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE).toString();
            if (!tree_nexus.startsWith(NexusConstants.NEXUS)) {
                System.out.println("tree Nexus output must begin with the #NEXUS header line");
                return false;
            }
            final String lower = tree_nexus.toLowerCase();
            final int taxa_start = lower.indexOf("begin taxa;");
            final int taxa_end = lower.indexOf("end;", taxa_start);
            final int ntax = lower.indexOf("ntax");
            if ((taxa_start < 0) || (ntax < 0)) {
                System.out.println("tree Nexus output must define its taxa (Taxa block with NTax)");
                return false;
            }
            if ((ntax < taxa_start) || (ntax > taxa_end) || (lower.indexOf("ntax", ntax + 1) >= 0)) {
                System.out.println("NTax must appear exactly once, inside the Taxa block");
                return false;
            }
            // (4) the tree NAME is written in single quotes, so an apostrophe inside it must be doubled (the
            // Nexus escape); unescaped it ends the name early and leaves a stray quote that swallows the rest.
            phy.setName("Seba's tree");
            final String named = new PhylogenyWriter()
                    .toNexus(phy, NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE).toString();
            if (!named.contains("Tree 'Seba''s tree'=")) {
                System.out.println("an apostrophe in the tree name must be escaped as '' in Nexus output, got: "
                        + named.substring(named.indexOf("Tree "), Math.min(named.length(), named.indexOf("Tree ") + 30)));
                return false;
            }
            return true;
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
    }

    // True iff any CHARACTERS block in the given Nexus text carries an NTax without a NEWTAXA -- the
    // spec-illegal combination that jebl (AliView) rejects. Case-insensitive; a DATA block is exempt.
    private static boolean violatesCharactersBlockNTaxRule(final String nexus) {
        final String lower = nexus.toLowerCase();
        int from = 0;
        while (true) {
            final int begin = lower.indexOf("begin characters;", from);
            if (begin < 0) {
                return false;
            }
            int end = lower.indexOf("end;", begin);
            if (end < 0) {
                end = lower.length();
            }
            final String block = lower.substring(begin, end);
            if (block.contains("ntax") && !block.contains("newtaxa")) {
                return true;
            }
            from = end;
        }
    }

    // A Nexus file that bundles a tree and a DATA/CHARACTERS sequence matrix: the matrix rows
    // must be attached to the tips as aligned molecular sequences. Covers the sequential matrix,
    // the direct-names case (no TAXLABELS/TRANSLATE table), and an interleaved matrix (whose
    // repeated ids must be concatenated, not overwritten).
    private static boolean testNexusTreeAndAlignment() {
        try {
            final NexusPhylogeniesParser parser = new NexusPhylogeniesParser();
            // (1) sequential matrix, taxa via a TAXLABELS block
            final StringBuffer seq_tl = new StringBuffer();
            seq_tl.append("#NEXUS\n");
            seq_tl.append("BEGIN TAXA;\n DIMENSIONS NTAX=4;\n TAXLABELS A B C D;\nEND;\n");
            seq_tl.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=10;\n FORMAT DATATYPE=DNA MISSING=? GAP=-;\n MATRIX\n");
            seq_tl.append("  A ACGT-ACGTA\n  B ACGTAACGTA\n  C ACGTTTCGTA\n  D ACGTTACG-A\n ;\nEND;\n");
            seq_tl.append("BEGIN TREES;\n TREE t1 = ((A,B),(C,D));\nEND;\n");
            parser.setSource(seq_tl);
            Phylogeny[] p = parser.parse();
            if (p.length != 1) {
                return false;
            }
            if (p[0].getNumberOfExternalNodes() != 4) {
                return false;
            }
            if (countAlignedTips(p[0]) != 4) {
                return false;
            }
            if (!alignedSeqOf(p[0], "A").equals("ACGT-ACGTA")) {
                return false;
            }
            // (2) direct-names: no TAXA/TAXLABELS and no TRANSLATE (the tree names its taxa directly).
            // Without the attach-gate fix this dropped the alignment entirely (0 tips).
            final StringBuffer direct = new StringBuffer();
            direct.append("#NEXUS\n");
            direct.append("BEGIN DATA;\n DIMENSIONS NTAX=4 NCHAR=10;\n FORMAT DATATYPE=DNA MISSING=? GAP=-;\n MATRIX\n");
            direct.append("  A ACGT-ACGTA\n  B ACGTAACGTA\n  C ACGTTTCGTA\n  D ACGTTACG-A\n ;\nEND;\n");
            direct.append("BEGIN TREES;\n TREE t1 = ((A,B),(C,D));\nEND;\n");
            parser.setSource(direct);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 4)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "C").equals("ACGTTTCGTA")) {
                return false;
            }
            // (3) interleaved matrix: each id appears in two blocks and must be concatenated.
            // Without the concatenation fix only the last block survived (len 5, not 10).
            final StringBuffer inter = new StringBuffer();
            inter.append("#NEXUS\n");
            inter.append("BEGIN TAXA;\n DIMENSIONS NTAX=4;\n TAXLABELS A B C D;\nEND;\n");
            inter.append("BEGIN CHARACTERS;\n DIMENSIONS NTAX=4 NCHAR=10;\n FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE;\n MATRIX\n");
            inter.append("  A ACGTT\n  B ACGTA\n  C ACGTT\n  D ACGTT\n\n");
            inter.append("  A ACGTA\n  B ACGTA\n  C ACGTA\n  D ACG-A\n ;\nEND;\n");
            inter.append("BEGIN TREES;\n TREE t1 = ((A,B),(C,D));\nEND;\n");
            parser.setSource(inter);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 4)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "A").equals("ACGTTACGTA") || (alignedSeqOf(p[0], "A").length() != 10)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "D").equals("ACGTTACG-A")) {
                return false;
            }
            // (4) residues split into space-separated blocks (a common readability convention):
            // the id is the first token, all following residue blocks are concatenated.
            final StringBuffer grouped = new StringBuffer();
            grouped.append("#NEXUS\n");
            grouped.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS fish frog;\nEND;\n");
            grouped.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=10;\n FORMAT DATATYPE=DNA;\n MATRIX\n");
            grouped.append("  fish  ACATA GAGGG\n  frog  ACATA GAGGT\n ;\nEND;\n");
            grouped.append("BEGIN TREES;\n TREE t = (fish, frog);\nEND;\n");
            parser.setSource(grouped);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "fish").equals("ACATAGAGGG") || (alignedSeqOf(p[0], "fish").length() != 10)) {
                return false;
            }
            // (5) a CHARLABELS sub-command (ending in ';') sits between FORMAT and MATRIX. It must be
            // skipped, not mistaken for the end of the block (which used to drop the whole matrix).
            final StringBuffer charlabels = new StringBuffer();
            charlabels.append("#NEXUS\n");
            charlabels.append("BEGIN TAXA;\n dimensions ntax=2;\n taxlabels A B;\nEND;\n");
            charlabels.append("BEGIN CHARACTERS;\n dimensions nchar=5;\n format datatype=protein gap=-;\n");
            charlabels.append(" charlabels 1 2 3 4 Five;\n matrix\nA MA-LL\nB MEATY\nEND;\n");
            charlabels.append("BEGIN TREES;\n tree t = ((A,B));\nEND;\n");
            parser.setSource(charlabels);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "A").equals("MA-LL") || !alignedSeqOf(p[0], "B").equals("MEATY")) {
                return false;
            }
            // (6) MATCHCHAR ('.' = same as the first/reference taxon at that position) + Nexus [ ] comments
            // (a standalone comment line and an inline one). Both must resolve/strip, not corrupt the row.
            final StringBuffer mc = new StringBuffer();
            mc.append("#NEXUS\n");
            mc.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS Ref Other;\nEND;\n");
            mc.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=6;\n FORMAT DATATYPE=DNA MATCHCHAR=.;\n MATRIX\n");
            mc.append("[ a standalone comment ]\n  Ref   ACGTAC\n  Other .C..T. [ inline comment ]\n ;\nEND;\n");
            mc.append("BEGIN TREES;\n TREE t = (Ref, Other);\nEND;\n");
            parser.setSource(mc);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            // '.' resolves against Ref (ACGTAC), it does NOT become a gap
            if (!alignedSeqOf(p[0], "Ref").equals("ACGTAC") || !alignedSeqOf(p[0], "Other").equals("ACGTTC")) {
                return false;
            }
            // (7) the matrix capitalizes the taxon names differently from the TAXLABELS/tree
            // ("Fish" vs "fish") -- the join must be case-insensitive.
            final StringBuffer casemix = new StringBuffer();
            casemix.append("#NEXUS\n");
            casemix.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS fish frog;\nEND;\n");
            casemix.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=4;\n FORMAT DATATYPE=DNA;\n MATRIX\n");
            casemix.append("  Fish ACGT\n  Frog ACGA\n ;\nEND;\n");
            casemix.append("BEGIN TREES;\n TREE t = (fish, frog);\nEND;\n");
            parser.setSource(casemix);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "fish").equals("ACGT")) {
                return false;
            }
            // (8) interleaved matrix WITH matchchar -- the cross-block absolute-offset resolution.
            final StringBuffer im = new StringBuffer();
            im.append("#NEXUS\n");
            im.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS Ref Other;\nEND;\n");
            im.append("BEGIN CHARACTERS;\n DIMENSIONS NTAX=2 NCHAR=8;\n FORMAT DATATYPE=DNA MATCHCHAR=. INTERLEAVE;\n MATRIX\n");
            im.append("  Ref   ACGT\n  Other .C.T\n\n  Ref   GGCA\n  Other ..A.\n ;\nEND;\n");
            im.append("BEGIN TREES;\n TREE t = (Ref, Other);\nEND;\n");
            parser.setSource(im);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "Ref").equals("ACGTGGCA") || !alignedSeqOf(p[0], "Other").equals("ACGTGGAA")) {
                return false;
            }
            // (9) a non-molecular (STANDARD/binary) matrix must attach NO sequences; the tree still parses.
            final StringBuffer std = new StringBuffer();
            std.append("#NEXUS\n");
            std.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS A B;\nEND;\n");
            std.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=4;\n FORMAT DATATYPE=STANDARD SYMBOLS=\"01\";\n MATRIX\n");
            std.append("  A 0101\n  B 0011\n ;\nEND;\n");
            std.append("BEGIN TREES;\n TREE t = (A, B);\nEND;\n");
            parser.setSource(std);
            p = parser.parse();
            if ((p.length != 1) || (p[0].getNumberOfExternalNodes() != 2) || (countAlignedTips(p[0]) != 0)) {
                return false;
            }
            // (10) a MULTI-LINE [ ] comment inside the matrix must be fully stripped -- not leak a prose
            // line as a spurious row (which could hijack the MATCHCHAR reference and corrupt other rows).
            final StringBuffer mlc = new StringBuffer();
            mlc.append("#NEXUS\n");
            mlc.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS Ref Other;\nEND;\n");
            mlc.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=6;\n FORMAT DATATYPE=DNA MATCHCHAR=.;\n MATRIX\n");
            mlc.append("[ a multi-line\n  comment here ]\n  Ref   ACGTAC\n  Other .C..T.\n ;\nEND;\n");
            mlc.append("BEGIN TREES;\n TREE t = (Ref, Other);\nEND;\n");
            parser.setSource(mlc);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "Ref").equals("ACGTAC") || !alignedSeqOf(p[0], "Other").equals("ACGTTC")) {
                return false;
            }
            // (11) underscore/space equivalence: with replace-underscores ON the tip becomes "Homo sapiens"
            // while the matrix keeps "Homo_sapiens" -- the join must canonicalize both.
            final NexusPhylogeniesParser underscore_parser = new NexusPhylogeniesParser();
            underscore_parser.setReplaceUnderscores(true);
            final StringBuffer us = new StringBuffer();
            us.append("#NEXUS\n");
            us.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS Homo_sapiens Pan_troglodytes;\nEND;\n");
            us.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=4;\n FORMAT DATATYPE=DNA;\n MATRIX\n");
            us.append("  Homo_sapiens    ACGT\n  Pan_troglodytes ACGA\n ;\nEND;\n");
            us.append("BEGIN TREES;\n TREE t = (Homo_sapiens, Pan_troglodytes);\nEND;\n");
            underscore_parser.setSource(us);
            p = underscore_parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "Homo sapiens").equals("ACGT")) {
                return false;
            }
            // (12) a quoted matrix taxon label containing a space ('Homo sapiens') must join to the tip.
            final StringBuffer q = new StringBuffer();
            q.append("#NEXUS\n");
            q.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS 'Homo sapiens' 'Pan troglodytes';\nEND;\n");
            q.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=4;\n FORMAT DATATYPE=DNA;\n MATRIX\n");
            q.append("  'Homo sapiens'    ACGT\n  'Pan troglodytes' ACGA\n ;\nEND;\n");
            q.append("BEGIN TREES;\n TREE t = (Homo_sapiens, Pan_troglodytes);\nEND;\n");
            parser.setSource(q);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                return false;
            }
            if (!alignedSeqOf(p[0], "Homo_sapiens").equals("ACGT")) {
                return false;
            }
            // (13) a HEADERLESS file (no #NEXUS line) must still parse, alignment included -- strict on
            // output (testNexusExportSpecCompliance), LENIENT on input (Postel's law). Pinned as a CONTRACT:
            // Archaeopteryx.js's parser skips #-lines and tolerates a headerless file the same way, so the
            // two implementations are aligned end to end; jebl behaves likewise. A future parser hardening
            // that starts REQUIRING the header would break real-world files and this symmetry.
            final StringBuffer hl = new StringBuffer();
            hl.append("BEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS A B;\nEND;\n");
            hl.append("BEGIN DATA;\n DIMENSIONS NTAX=2 NCHAR=4;\n FORMAT DATATYPE=DNA;\n MATRIX\n");
            hl.append("  A ACGT\n  B ACGA\n ;\nEND;\n");
            hl.append("BEGIN TREES;\n TREE t = (A,B);\nEND;\n");
            parser.setSource(hl);
            p = parser.parse();
            if ((p.length != 1) || (p[0].getNumberOfExternalNodes() != 2) || (countAlignedTips(p[0]) != 2)) {
                System.out.println("a headerless (no #NEXUS) file must parse, alignment included");
                return false;
            }
        }
        catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    // Quoted Nexus/Newick labels: the '' escape must be UN-DOUBLED, not stripped.
    // Nexus quotes a label containing a space or a special character in single quotes and writes a
    // literal apostrophe as two apostrophes. Every reader path here used to drop every quote
    // character instead, so "Seba's bat" came back as "Sebas bat" -- and forester's own Nexus writer
    // escapes correctly, so the round trip was lossy on the way back IN. Two of these cases are
    // silent CORRUPTION rather than a lost apostrophe: a quoted TAXLABEL containing a space was split
    // into several labels, which then line up with the wrong tips.
    // A bare integer in a TREES block is ambiguous: a TAXLABELS index (legal Nexus without a TRANSLATE
    // table) or an ordinary tip NAME. Deciding per node silently renamed a real tip to an unrelated
    // taxon -- worse than the crash it sits next to, because the tree still looks plausible. The index
    // reading is taken only when the WHOLE tree reads as index references.
    private static boolean testNexusTaxlabelsIndices() {
        try {
            final NexusPhylogeniesParser parser = new NexusPhylogeniesParser();
            // (1) every tip a number, every one in range -> genuine index references, resolved.
            // (The real-file version of this is testNexusTreeParsingTranslating on nexus_test_5.nex.)
            final StringBuffer all = new StringBuffer();
            all.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=3;\n TAXLABELS Homo Pan Gorilla;\nEND;\n");
            all.append("BEGIN TREES;\n TREE t1 = [&R] ((1,2),3);\nEND;\n");
            parser.setSource(all);
            Phylogeny[] p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[Homo][Pan][Gorilla]")) {
                System.out.println("an all-numeric in-range tree must resolve as indices, got " + tipNamesOf(p[0]));
                return false;
            }
            // (2) MIXED: a tree that names some tips cannot be using index references, so a numeric tip
            // name is a NAME. This used to rename tip "2" to the unrelated taxon "Pan", silently.
            final StringBuffer mixed = new StringBuffer();
            mixed.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS Homo Pan;\nEND;\n");
            mixed.append("BEGIN TREES;\n TREE t1 = [&R] (2,(Gorilla,Pongo));\nEND;\n");
            parser.setSource(mixed);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[2][Gorilla][Pongo]")) {
                System.out.println("a numeric tip name in a MIXED tree must be kept, got " + tipNamesOf(p[0]));
                return false;
            }
            // (3) all numeric but ONE out of range: all-or-nothing, so no half-renamed tree. This is the
            // real accession case -- a tree of bare accessions where one happens to be <= NTAX.
            final StringBuffer part = new StringBuffer();
            part.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=3;\n TAXLABELS Homo Pan Gorilla;\nEND;\n");
            part.append("BEGIN TREES;\n TREE t1 = [&R] ((1,2),99);\nEND;\n");
            parser.setSource(part);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[1][2][99]")) {
                System.out.println("one out-of-range index must leave the whole tree alone, got " + tipNamesOf(p[0]));
                return false;
            }
            // (4) a TRANSLATE table is the explicit, unambiguous form and is unaffected by any of this
            final StringBuffer tr = new StringBuffer();
            tr.append("#NEXUS\nBEGIN TREES;\n TRANSLATE\n  1 Homo,\n  2 Pan\n ;\n");
            tr.append(" TREE t1 = [&R] (1,2);\nEND;\n");
            parser.setSource(tr);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[Homo][Pan]")) {
                System.out.println("TRANSLATE must still resolve, got " + tipNamesOf(p[0]));
                return false;
            }
            // (5) zero is not a 1-based index
            final StringBuffer zero = new StringBuffer();
            zero.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS Homo Pan;\nEND;\n");
            zero.append("BEGIN TREES;\n TREE t1 = [&R] (0,1);\nEND;\n");
            parser.setSource(zero);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[0][1]")) {
                System.out.println("index 0 must not resolve, got " + tipNamesOf(p[0]));
                return false;
            }
        }
        catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNexusQuotedLabels() {
        try {
            // (1) the pure un-quoting rule
            if (!ParserUtils.unquoteLabel("'Seba''s bat'").equals("Seba's bat")) {
                System.out.println("'' inside a quoted label must un-double to one apostrophe");
                return false;
            }
            if (!ParserUtils.unquoteLabel("\"Seba's tree\"").equals("Seba's tree")) {
                System.out.println("a double-quoted label must keep an apostrophe inside it");
                return false;
            }
            if (!ParserUtils.unquoteLabel("''''").equals("'")) {
                return false;
            }
            if (!ParserUtils.unquoteLabel("''").equals("")) {
                return false;
            }
            if (!ParserUtils.unquoteLabel("plain").equals("plain")) {
                return false;
            }
            // a token that is not well-formed stays lenient (stray quotes dropped), as before
            if (!ParserUtils.unquoteLabel("'dangling").equals("dangling")) {
                return false;
            }
            if (ParserUtils.unquoteLabel(null) != null) {
                return false;
            }
            // (2) the quote-aware whitespace split: a quoted label containing a space is ONE token
            List<String> tokens = ParserUtils.splitWhitespaceOutsideQuotes("'Seba''s bat' 'O''Neil sp.' plain");
            if ((tokens.size() != 3) || !tokens.get(0).equals("'Seba''s bat'") || !tokens.get(2).equals("plain")) {
                System.out.println("a quoted label containing a space must stay one token, got " + tokens);
                return false;
            }
            // a quote INSIDE a word is a character of that word, not an opener
            tokens = ParserUtils.splitWhitespaceOutsideQuotes("O'Neil sp.");
            if ((tokens.size() != 2) || !tokens.get(0).equals("O'Neil")) {
                return false;
            }
            // CONSECUTIVE doubled quotes must EACH keep us inside the run -- if a pair merely ended the
            // run, the space after it would split the label and we would be back to the silent
            // corruption of (4). Two pairs in a row is what a single-pair lookahead can get wrong.
            tokens = ParserUtils.splitWhitespaceOutsideQuotes("'a''''b c' plain");
            if ((tokens.size() != 2) || !tokens.get(0).equals("'a''''b c'")) {
                System.out.println("consecutive '' pairs must stay inside the quoted run, got " + tokens);
                return false;
            }
            if (!ParserUtils.unquoteLabel(tokens.get(0)).equals("a''b c")) {
                System.out.println("two '' pairs must un-double to two apostrophes, got ["
                        + ParserUtils.unquoteLabel(tokens.get(0)) + "]");
                return false;
            }
            final NexusPhylogeniesParser parser = new NexusPhylogeniesParser();
            // (3) the tree NAME, in both the '' form forester writes and the "..." form
            final StringBuffer nm = new StringBuffer();
            nm.append("#NEXUS\nBEGIN TREES;\n TREE 'Seba''s tree' = [&R] (A,B);\nEND;\n");
            parser.setSource(nm);
            Phylogeny[] p = parser.parse();
            if ((p.length != 1) || !"Seba's tree".equals(p[0].getName())) {
                System.out.println("quoted tree name: expected [Seba's tree], got [" + p[0].getName() + "]");
                return false;
            }
            final StringBuffer nm2 = new StringBuffer();
            nm2.append("#NEXUS\nBEGIN TREES;\n TREE \"Seba's tree\" = [&R] (A,B);\nEND;\n");
            parser.setSource(nm2);
            p = parser.parse();
            if ((p.length != 1) || !"Seba's tree".equals(p[0].getName())) {
                return false;
            }
            // (4) TAXLABELS: two quoted labels, each containing a space AND an escaped apostrophe.
            // The whitespace split used to make FOUR labels out of these two, so the tips came back
            // named "Sebas" and "bat" -- the wrong names, silently.
            final StringBuffer tl = new StringBuffer();
            tl.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS 'Seba''s bat' 'O''Neil sp.';\nEND;\n");
            tl.append("BEGIN TREES;\n TREE t1 = [&R] (1,2);\nEND;\n");
            parser.setSource(tl);
            p = parser.parse();
            if ((p.length != 1) || (p[0].getNumberOfExternalNodes() != 2)) {
                return false;
            }
            if (!tipNamesOf(p[0]).equals("[Seba's bat][O'Neil sp.]")) {
                System.out.println("quoted TAXLABELS: got " + tipNamesOf(p[0]));
                return false;
            }
            // (5) TRANSLATE values
            final StringBuffer tr = new StringBuffer();
            tr.append("#NEXUS\nBEGIN TREES;\n TRANSLATE\n  1 'Seba''s bat',\n  2 'O''Neil sp.'\n ;\n");
            tr.append(" TREE t1 = [&R] (1,2);\nEND;\n");
            parser.setSource(tr);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[Seba's bat][O'Neil sp.]")) {
                System.out.println("quoted TRANSLATE: got " + tipNamesOf(p[0]));
                return false;
            }
            // (6) a tip label quoted in the tree body itself (the NHX scanner)
            final StringBuffer tb = new StringBuffer();
            tb.append("#NEXUS\nBEGIN TREES;\n TREE t1 = [&R] ('Seba''s bat',plain);\nEND;\n");
            parser.setSource(tb);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[Seba's bat][plain]")) {
                System.out.println("quoted tip label in the tree body: got " + tipNamesOf(p[0]));
                return false;
            }
            // (7) a quoted MATRIX row id: the closing quote is the first one that is NOT doubled, so
            // the row still joins to its tip instead of being skipped as unparseable
            final StringBuffer mx = new StringBuffer();
            mx.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS 'Seba''s bat' plain;\nEND;\n");
            mx.append("BEGIN CHARACTERS;\n DIMENSIONS NCHAR=4;\n FORMAT DATATYPE=DNA;\n MATRIX\n");
            mx.append("  'Seba''s bat' ACGT\n  plain TTTT\n ;\nEND;\n");
            mx.append("BEGIN TREES;\n TREE t1 = [&R] (1,2);\nEND;\n");
            parser.setSource(mx);
            p = parser.parse();
            if ((p.length != 1) || (countAlignedTips(p[0]) != 2)) {
                System.out.println("a quoted matrix row id must still join to its tip");
                return false;
            }
            if (!alignedSeqOf(p[0], "Seba's bat").equals("ACGT")) {
                return false;
            }
            // (8) a tip NAME that is a number is only a TAXLABELS index when the WHOLE tree reads as
            // index references (see testNexusTaxlabelsIndices). Real trees have tips named with a bare
            // accession (e.g. 92829); indexing on it threw IndexOutOfBounds and lost the whole file.
            final StringBuffer oob = new StringBuffer();
            oob.append("#NEXUS\nBEGIN TAXA;\n DIMENSIONS NTAX=2;\n TAXLABELS A B;\nEND;\n");
            oob.append("BEGIN TREES;\n TREE t1 = [&R] (92829,1);\nEND;\n");
            parser.setSource(oob);
            p = parser.parse();
            if ((p.length != 1) || !tipNamesOf(p[0]).equals("[92829][1]")) {
                System.out.println("an out-of-range numeric tip name must be kept, got " + tipNamesOf(p[0]));
                return false;
            }
            // (9) end to end through forester's OWN writer: the apostrophes must survive the round trip
            final Phylogeny rt = Phylogeny.createInstanceFromNhxString("(X,Y)");
            rt.setName("Seba's tree");
            rt.getExternalNodes().get(0).setName("Seba's bat");
            rt.getExternalNodes().get(1).setName("O'Neil sp.");
            final StringBuffer written = new PhylogenyWriter().toNexus(rt, NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE);
            parser.setSource(written);
            p = parser.parse();
            if ((p.length != 1) || !"Seba's tree".equals(p[0].getName())
                    || !tipNamesOf(p[0]).equals("[Seba's bat][O'Neil sp.]")) {
                System.out.println("Nexus round trip lost an apostrophe: name [" + p[0].getName() + "] tips "
                        + tipNamesOf(p[0]));
                return false;
            }
        }
        catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static String tipNamesOf(final Phylogeny p) {
        final StringBuilder sb = new StringBuilder();
        for (final PhylogenyNode node : p.getExternalNodes()) {
            sb.append("[").append(node.getName()).append("]");
        }
        return sb.toString();
    }

    private static int countAlignedTips(final Phylogeny p) {
        int n = 0;
        for (final PhylogenyNode node : p.getExternalNodes()) {
            if (node.getNodeData().isHasSequence()) {
                final org.forester.phylogeny.data.Sequence s = node.getNodeData().getSequence();
                final String ms = s.getMolecularSequence();
                if (s.isMolecularSequenceAligned() && (ms != null) && (ms.length() > 0)) {
                    n++;
                }
            }
        }
        return n;
    }

    private static String alignedSeqOf(final Phylogeny p, final String name) {
        return p.getNode(name).getNodeData().getSequence().getMolecularSequence();
    }

    private static boolean testNexusTreeParsing() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final NexusPhylogeniesParser parser = new NexusPhylogeniesParser();
            Phylogeny[] phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_1.nex", parser);
            if (phylogenies.length != 1) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 25) {
                return false;
            }
            if (!phylogenies[0].getName().equals("")) {
                return false;
            }
            phylogenies = null;
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_2.nex", parser);
            if (phylogenies.length != 1) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phylogenies[0].getName().equals("name")) {
                return false;
            }
            phylogenies = null;
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_3.nex", parser);
            if (phylogenies.length != 1) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[0].getName().equals("")) {
                return false;
            }
            if (phylogenies[0].isRooted()) {
                return false;
            }
            phylogenies = null;
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_4.nex", parser);
            if (phylogenies.length != 18) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phylogenies[0].getName().equals("tree 0")) {
                return false;
            }
            if (!phylogenies[1].getName().equals("tree 1")) {
                return false;
            }
            if (phylogenies[1].getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (phylogenies[2].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (phylogenies[3].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (phylogenies[4].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (phylogenies[5].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (phylogenies[6].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (phylogenies[7].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[8].getName().equals("tree 8")) {
                return false;
            }
            if (phylogenies[8].isRooted()) {
                return false;
            }
            if (phylogenies[8].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[9].getName().equals("tree 9")) {
                return false;
            }
            if (!phylogenies[9].isRooted()) {
                return false;
            }
            if (phylogenies[9].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[10].getName().equals("tree 10")) {
                return false;
            }
            if (!phylogenies[10].isRooted()) {
                return false;
            }
            if (phylogenies[10].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[11].getName().equals("tree 11")) {
                return false;
            }
            if (phylogenies[11].isRooted()) {
                return false;
            }
            if (phylogenies[11].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[12].getName().equals("tree 12")) {
                return false;
            }
            if (!phylogenies[12].isRooted()) {
                return false;
            }
            if (phylogenies[12].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[13].getName().equals("tree 13")) {
                return false;
            }
            if (!phylogenies[13].isRooted()) {
                return false;
            }
            if (phylogenies[13].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[14].getName().equals("tree 14")) {
                return false;
            }
            if (!phylogenies[14].isRooted()) {
                return false;
            }
            if (phylogenies[14].getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phylogenies[15].getName().equals("tree 15")) {
                return false;
            }
            if (phylogenies[15].isRooted()) {
                return false;
            }
            if (phylogenies[15].getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phylogenies[16].getName().equals("tree 16")) {
                return false;
            }
            if (!phylogenies[16].isRooted()) {
                return false;
            }
            if (phylogenies[16].getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phylogenies[17].getName().equals("tree 17")) {
                return false;
            }
            if (phylogenies[17].isRooted()) {
                return false;
            }
            if (phylogenies[17].getNumberOfExternalNodes() != 10) {
                return false;
            }
            final NexusPhylogeniesParser p2 = new NexusPhylogeniesParser();
            phylogenies = null;
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "S15613.nex", p2);
            if (phylogenies.length != 9) {
                return false;
            }
            if (!isEqual(0.48039661496919533,
                    phylogenies[0].getNode("Diadocidia_spinosula").getDistanceToParent())) {
                return false;
            }
            if (!isEqual(0.3959796191512233,
                    phylogenies[0].getNode("Diadocidia_stanfordensis").getDistanceToParent())) {
                return false;
            }
            if (!phylogenies[0].getName().equals("Family Diadocidiidae MLT (Imported_tree_0)")) {
                return false;
            }
            if (!phylogenies[1].getName().equals("Family Diadocidiidae BAT (con_50_majrule)")) {
                return false;
            }
            if (!phylogenies[2].getName().equals("Family Diadocidiidae BAT (con_50_majrule)")) {
                return false;
            }
            if (!isEqual(0.065284, phylogenies[7].getNode("Bradysia_amoena").getDistanceToParent())) {
                return false;
            }
            if (!isEqual(0.065284, phylogenies[8].getNode("Bradysia_amoena").getDistanceToParent())) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNexusTreeParsingIterating() {
        try {
            final NexusPhylogeniesParser p = new NexusPhylogeniesParser();
            p.setSource(Test.PATH_TO_TEST_DATA + "nexus_test_1.nex");
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 25) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 25) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            p.setSource(Test.PATH_TO_TEST_DATA + "nexus_test_2.nex");
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phy.getName().equals("name")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phy.getName().equals("name")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            p.setSource(Test.PATH_TO_TEST_DATA + "nexus_test_3.nex");
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            //
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            //
            p.setSource(Test.PATH_TO_TEST_DATA + "nexus_test_4_1.nex");
            if (!p.hasNext()) {
                return false;
            }
            //0
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phy.getName().equals("tree 0")) {
                return false;
            }
            //1
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phy.getName().equals("tree 1")) {
                return false;
            }
            //2
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 3) {
                System.out.println(phy.toString());
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //3
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 4) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //4
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 5) {
                System.out.println(phy.getNumberOfExternalNodes());
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //5
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //6
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 2) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //7
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((a,b),c);")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //8
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((AA,BB),CC);")) {
                return false;
            }
            if (!phy.getName().equals("tree 8")) {
                return false;
            }
            //9
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((a,b),cc);")) {
                return false;
            }
            if (!phy.getName().equals("tree 9")) {
                return false;
            }
            //10
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((a,b),c);")) {
                return false;
            }
            if (!phy.getName().equals("tree 10")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //11
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((1,2),3);")) {
                return false;
            }
            if (!phy.getName().equals("tree 11")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //12
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((aa,bb),cc);")) {
                return false;
            }
            if (!phy.getName().equals("tree 12")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //13
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.toNewHampshire().equals("((a,b),c);")) {
                return false;
            }
            if (!phy.getName().equals("tree 13")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //14
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 10) {
                System.out.println(phy.getNumberOfExternalNodes());
                return false;
            }
            if (!phy.toNewHampshire()
                    .equals("(1:0.212481,8:0.297838,(9:0.222729,((6:0.201563,7:0.194547):0.282035,(4:1.146091,(3:1.008881,(10:0.384105,(2:0.235682,5:0.353432):0.32368):0.103875):0.41354):0.254687):0.095341):0.079254):0.0;")) {
                System.out.println(phy.toNewHampshire());
                return false;
            }
            if (!phy.getName().equals("tree 14")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //15
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 10) {
                System.out.println(phy.getNumberOfExternalNodes());
                return false;
            }
            if (!phy.toNewHampshire()
                    .equals("(1:0.212481,8:0.297838,(9:0.222729,((6:0.201563,7:0.194547):0.282035,(4:1.146091,(3:1.008881,(10:0.384105,(2:0.235682,5:0.353432):0.32368):0.103875):0.41354):0.254687):0.095341):0.079254):0.0;")) {
                System.out.println(phy.toNewHampshire());
                return false;
            }
            if (!phy.getName().equals("tree 15")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //16
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 10) {
                System.out.println(phy.getNumberOfExternalNodes());
                return false;
            }
            if (!phy.toNewHampshire()
                    .equals("(1:0.212481,8:0.297838,(9:0.222729,((6:0.201563,7:0.194547):0.282035,(4:1.146091,(3:1.008881,(10:0.384105,(2:0.235682,5:0.353432):0.32368):0.103875):0.41354):0.254687):0.095341):0.079254):0.0;")) {
                System.out.println(phy.toNewHampshire());
                return false;
            }
            if (!phy.getName().equals("tree 16")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //17
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy.getNumberOfExternalNodes() != 10) {
                System.out.println(phy.getNumberOfExternalNodes());
                return false;
            }
            if (!phy.toNewHampshire()
                    .equals("(1:0.212481,8:0.297838,(9:0.222729,((6:0.201563,7:0.194547):0.282035,(4:1.146091,(3:1.008881,(10:0.384105,(2:0.235682,5:0.353432):0.32368):0.103875):0.41354):0.254687):0.095341):0.079254):0.0;")) {
                System.out.println(phy.toNewHampshire());
                return false;
            }
            if (!phy.getName().equals("tree 17")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //
            if (p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy != null) {
                return false;
            }
            p.reset();
            //0
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phy.getName().equals("tree 0")) {
                return false;
            }
            //1
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 10) {
                return false;
            }
            if (!phy.getName().equals("tree 1")) {
                return false;
            }
            //2
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //3
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 4) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //4
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 5) {
                System.out.println(phy.getNumberOfExternalNodes());
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (!phy.isRooted()) {
                return false;
            }
            //5
            if (!p.hasNext()) {
                return false;
            }
            phy = p.next();
            if (phy == null) {
                return false;
            }
            if (phy.getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phy.getName().equals("")) {
                return false;
            }
            if (phy.isRooted()) {
                return false;
            }
            //
            final NexusPhylogeniesParser p2 = new NexusPhylogeniesParser();
            p2.setSource(Test.PATH_TO_TEST_DATA + "S15613.nex");
            // 0
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            if (!isEqual(0.48039661496919533, phy.getNode("Diadocidia_spinosula").getDistanceToParent())) {
                return false;
            }
            if (!isEqual(0.3959796191512233, phy.getNode("Diadocidia_stanfordensis").getDistanceToParent())) {
                return false;
            }
            // 1
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 2
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 3
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 4
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 5
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 6
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 7
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            // 8
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            if (!isEqual(0.065284, phy.getNode("Bradysia_amoena").getDistanceToParent())) {
                return false;
            }
            if (p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            if (phy != null) {
                return false;
            }
            // 0
            p2.reset();
            if (!p2.hasNext()) {
                return false;
            }
            phy = p2.next();
            if (!isEqual(0.48039661496919533, phy.getNode("Diadocidia_spinosula").getDistanceToParent())) {
                return false;
            }
            if (!isEqual(0.3959796191512233, phy.getNode("Diadocidia_stanfordensis").getDistanceToParent())) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNexusTreeParsingTranslating() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final NexusPhylogeniesParser parser = new NexusPhylogeniesParser();
            Phylogeny[] phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_5.nex", parser);
            if (phylogenies.length != 1) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[0].getName().equals("Tree0")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            phylogenies = null;
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_6.nex", parser);
            if (phylogenies.length != 3) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[0].getName().equals("Tree0")) {
                return false;
            }
            if (phylogenies[0].isRooted()) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            if (phylogenies[1].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[1].getName().equals("Tree1")) {
                return false;
            }
            if (phylogenies[1].isRooted()) {
                return false;
            }
            if (!phylogenies[1].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[1].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[1].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            if (phylogenies[2].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[2].getName().equals("Tree2")) {
                return false;
            }
            if (!phylogenies[2].isRooted()) {
                return false;
            }
            if (!phylogenies[2].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[2].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[2].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            phylogenies = null;
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "nexus_test_7.nex", parser);
            if (phylogenies.length != 3) {
                return false;
            }
            if (phylogenies[0].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[0].getName().equals("Tree0")) {
                return false;
            }
            if (phylogenies[0].isRooted()) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[0].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            if (phylogenies[1].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[1].getName().equals("Tree1")) {
                return false;
            }
            if (phylogenies[1].isRooted()) {
                return false;
            }
            if (!phylogenies[1].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[1].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[1].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            if (phylogenies[2].getNumberOfExternalNodes() != 3) {
                return false;
            }
            if (!phylogenies[2].getName().equals("Tree2")) {
                return false;
            }
            if (!phylogenies[2].isRooted()) {
                return false;
            }
            if (!phylogenies[2].getFirstExternalNode().getName().equals("Scarabaeus")) {
                return false;
            }
            if (!phylogenies[2].getFirstExternalNode().getNextExternalNode().getName().equals("Drosophila")) {
                return false;
            }
            if (!phylogenies[2].getFirstExternalNode().getNextExternalNode().getNextExternalNode().getName()
                    .equals("Aranaeus")) {
                return false;
            }
            phylogenies = factory.create(Test.PATH_TO_TEST_DATA + "S14117.nex", parser);
            if (phylogenies.length != 3) {
                return false;
            }
            if (!isEqual(phylogenies[2].getNode("Aloysia lycioides 251-76-02169").getDistanceToParent(),
                    0.00100049)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHParsing() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p1 = factory.create("(A,B1)", new NHXParser())[0];
            if (!p1.toNewHampshireX().equals("(A,B1)")) {
                return false;
            }
            final NHXParser nhxp = new NHXParser();
            nhxp.setTaxonomyExtraction(NHXParser.TAXONOMY_EXTRACTION.NO);
            nhxp.setReplaceUnderscores(true);
            final Phylogeny uc0 = factory.create("(A__A_,_B_B)", nhxp)[0];
            if (!uc0.getRoot().getChildNode(0).getName().equals("A A")) {
                return false;
            }
            if (!uc0.getRoot().getChildNode(1).getName().equals("B B")) {
                return false;
            }
            final Phylogeny p1b = factory
                    .create("   \n  \t  \b   \r \f   ; (  \n  \t  \b   \r \f; A ;  \n  \t  \b   \r \f,  \n  \t  \b   \r \f; B ;   \n  \t  \b   \r \f 1  \n  \t  \b   \r \f ;  \n  \t  \b   \r \f );;;;; \n  \t  \b   \r \f;;;  \n  \t  \b   \r \f ",
                            new NHXParser())[0];
            if (!p1b.toNewHampshireX().equals("(';A;',';B;1;')")) {
                return false;
            }
            if (!p1b.toNewHampshire().equals("(';A;',';B;1;');")) {
                return false;
            }
            final Phylogeny p2 = factory.create(new StringBuffer("(A,B2)").toString(), new NHXParser())[0];
            final Phylogeny p3 = factory.create(new char[]{'(', 'A', ',', 'B', '3', ')'}, new NHXParser())[0];
            final Phylogeny p4 = factory.create("(A,B4);", new NHXParser())[0];
            final Phylogeny p5 = factory.create(new StringBuffer("(A,B5);").toString(), new NHXParser())[0];
            final Phylogeny[] p7 = factory.create("(A,B7);(C,D7)", new NHXParser());
            final Phylogeny[] p8 = factory.create("(A,B8) (C,D8)", new NHXParser());
            final Phylogeny[] p9 = factory.create("(A,B9)\n(C,D9)", new NHXParser());
            final Phylogeny[] p10 = factory.create("(A,B10);(C,D10);", new NHXParser());
            final Phylogeny[] p11 = factory.create("(A,B11);(C,D11) (E,F11)\t(G,H11)", new NHXParser());
            final Phylogeny[] p12 = factory.create("(A,B12) (C,D12) (E,F12) (G,H12)", new NHXParser());
            final Phylogeny[] p13 = factory.create(" ; (;A; , ; B ; 1  3 ; \n)\t ( \n ;"
                            + " C ; ,; D;13;);;;;;;(;E;,;F;13 ;) ; " + "; ; ( \t\n\r\b; G ;, ;H ;1 3; )  ;  ;   ;",
                    new NHXParser());
            if (!p13[0].toNewHampshireX().equals("(';A;',';B;13;')")) {
                return false;
            }
            if (!p13[1].toNewHampshireX().equals("(';C;',';D;13;')")) {
                return false;
            }
            if (!p13[2].toNewHampshireX().equals("(';E;',';F;13;')")) {
                return false;
            }
            if (!p13[3].toNewHampshireX().equals("(';G;',';H;13;')")) {
                return false;
            }
            final Phylogeny[] p14 = factory.create("(A,B14)ab", new NHXParser());
            final Phylogeny[] p15 = factory.create("(A,B15)ab;", new NHXParser());
            final String p16_S = "((A,B),C)";
            final Phylogeny[] p16 = factory.create(p16_S, new NHXParser());
            if (p16.length != 1) {
                return false;
            }
            if (!p16[0].toNewHampshireX().equals(p16_S)) {
                return false;
            }
            final String p17_S = "(C,(A,B))";
            final Phylogeny[] p17 = factory.create(p17_S, new NHXParser());
            if (p17.length != 1) {
                return false;
            }
            if (!p17[0].toNewHampshireX().equals(p17_S)) {
                return false;
            }
            final String p18_S = "((A,B),(C,D))";
            final Phylogeny[] p18 = factory.create(p18_S, new NHXParser());
            if (p18.length != 1) {
                return false;
            }
            if (!p18[0].toNewHampshireX().equals(p18_S)) {
                return false;
            }
            final String p19_S = "(((A,B),C),D)";
            final Phylogeny[] p19 = factory.create(p19_S, new NHXParser());
            if (p19.length != 1) {
                return false;
            }
            if (!p19[0].toNewHampshireX().equals(p19_S)) {
                return false;
            }
            final String p20_S = "(A,(B,(C,D)))";
            final Phylogeny[] p20 = factory.create(p20_S, new NHXParser());
            if (p20.length != 1) {
                return false;
            }
            if (!p20[0].toNewHampshireX().equals(p20_S)) {
                return false;
            }
            final String p21_S = "(A,(B,(C,(D,E))))";
            final Phylogeny[] p21 = factory.create(p21_S, new NHXParser());
            if (p21.length != 1) {
                return false;
            }
            if (!p21[0].toNewHampshireX().equals(p21_S)) {
                return false;
            }
            final String p22_S = "((((A,B),C),D),E)";
            final Phylogeny[] p22 = factory.create(p22_S, new NHXParser());
            if (p22.length != 1) {
                return false;
            }
            if (!p22[0].toNewHampshireX().equals(p22_S)) {
                return false;
            }
            final String p23_S = "(A,(B,(C,(D,E)de)cde)bcde)abcde";
            final Phylogeny[] p23 = factory.create(p23_S, new NHXParser());
            if (p23.length != 1) {
                System.out.println("xl=" + p23.length);
                System.exit(-1);
                return false;
            }
            if (!p23[0].toNewHampshireX().equals(p23_S)) {
                return false;
            }
            final String p24_S = "((((A,B)ab,C)abc,D)abcd,E)abcde";
            final Phylogeny[] p24 = factory.create(p24_S, new NHXParser());
            if (p24.length != 1) {
                return false;
            }
            if (!p24[0].toNewHampshireX().equals(p24_S)) {
                return false;
            }
            final String p241_S1 = "(A,(B,(C,(D,E)de)cde)bcde)abcde";
            final String p241_S2 = "((((A,B)ab,C)abc,D)abcd,E)abcde";
            final Phylogeny[] p241 = factory.create(p241_S1 + p241_S2, new NHXParser());
            if (p241.length != 2) {
                return false;
            }
            if (!p241[0].toNewHampshireX().equals(p241_S1)) {
                return false;
            }
            if (!p241[1].toNewHampshireX().equals(p241_S2)) {
                return false;
            }
            final String p25_S = "((((((((((((((A,B)ab,C)abc,D)abcd,E)"
                    + "abcde,(B,(C,(D,E)de)cde)bcde)abcde,(B,((A,(B,(C,(D,"
                    + "E)de)cde)bcde)abcde,(D,E)de)cde)bcde)abcde,B)ab,C)"
                    + "abc,((((A,B)ab,C)abc,D)abcd,E)abcde)abcd,E)abcde,"
                    + "((((A,((((((((A,B)ab,C)abc,((((A,B)ab,C)abc,D)abcd,"
                    + "E)abcde)abcd,E)abcde,((((A,B)ab,C)abc,D)abcd,E)abcde)"
                    + "ab,C)abc,((((A,B)ab,C)abc,D)abcd,E)abcde)abcd,E)abcde"
                    + ")ab,C)abc,D)abcd,E)abcde)ab,C)abc,((((A,B)ab,C)abc,D)" + "abcd,E)abcde)abcd,E)abcde";
            final Phylogeny[] p25 = factory.create(p25_S, new NHXParser());
            if (!p25[0].toNewHampshireX().equals(p25_S)) {
                return false;
            }
            final String p26_S = "(A,B)ab";
            final Phylogeny[] p26 = factory.create(p26_S, new NHXParser());
            if (!p26[0].toNewHampshireX().equals(p26_S)) {
                return false;
            }
            final String p27_S = "((((A,B)ab,C)abc,D)abcd,E)abcde";
            final Phylogeny[] p27s = factory.create(p27_S, new NHXParser());
            if (p27s.length != 1) {
                System.out.println("xxl=" + p27s.length);
                System.exit(-1);
                return false;
            }
            if (!p27s[0].toNewHampshireX().equals(p27_S)) {
                System.out.println(p27s[0].toNewHampshireX());
                System.exit(-1);
                return false;
            }
            final Phylogeny[] p27 = factory.create(new File(Test.PATH_TO_TEST_DATA + "phylogeny27.nhx"),
                    new NHXParser());
            if (p27.length != 1) {
                System.out.println("yl=" + p27.length);
                System.exit(-1);
                return false;
            }
            if (!p27[0].toNewHampshireX().equals(p27_S)) {
                System.out.println(p27[0].toNewHampshireX());
                System.exit(-1);
                return false;
            }
            final String p28_S1 = "((((A,B)ab,C)abc,D)abcd,E)abcde";
            final String p28_S2 = "(A,(B,(C,(D,E)de)cde)bcde)abcde";
            final String p28_S3 = "(A,B)ab";
            final Phylogeny[] p28 = factory.create(new File(Test.PATH_TO_TEST_DATA + "phylogeny28.nhx"),
                    new NHXParser());
            if (!p28[0].toNewHampshireX().equals(p28_S1)) {
                return false;
            }
            if (!p28[1].toNewHampshireX().equals(p28_S2)) {
                return false;
            }
            if (!p28[2].toNewHampshireX().equals(p28_S3)) {
                return false;
            }
            if (!p28[3].toNewHampshireX().equals("((((A,B),C),D),';E;')")) {
                return false;
            }
            if (p28.length != 4) {
                return false;
            }
            final String p29_S = "((((A:0.01,B:0.684)ab:0.345,C:0.3451)abc:0.3451,D:1.5)abcd:0.134,E:0.32)abcde:0.1345";
            final Phylogeny[] p29 = factory.create(p29_S, new NHXParser());
            if (!p29[0].toNewHampshireX().equals(p29_S)) {
                return false;
            }
            final String p30_S = "((((A:0.01,B:0.02):0.93,C:0.04):0.05,D:1.4):0.06,E):0.72";
            final Phylogeny[] p30 = factory.create(p30_S, new NHXParser());
            if (!p30[0].toNewHampshireX().equals(p30_S)) {
                return false;
            }
            final String p32_S = " ;   ; 	\n  \t  \b   \f  \r  ;;;;;; ";
            final Phylogeny[] p32 = factory.create(p32_S, new NHXParser());
            if ((p32.length != 0)) {
                return false;
            }
            final String p33_S = "A";
            final Phylogeny[] p33 = factory.create(p33_S, new NHXParser());
            if (!p33[0].toNewHampshireX().equals(p33_S)) {
                return false;
            }
            final String p34_S = "B;";
            final Phylogeny[] p34 = factory.create(p34_S, new NHXParser());
            if (!p34[0].toNewHampshireX().equals("B")) {
                return false;
            }
            final String p35_S = "B:0.2";
            final Phylogeny[] p35 = factory.create(p35_S, new NHXParser());
            if (!p35[0].toNewHampshireX().equals(p35_S)) {
                return false;
            }
            final String p36_S = "(A)";
            final Phylogeny[] p36 = factory.create(p36_S, new NHXParser());
            if (!p36[0].toNewHampshireX().equals(p36_S)) {
                return false;
            }
            final String p37_S = "((A))";
            final Phylogeny[] p37 = factory.create(p37_S, new NHXParser());
            if (!p37[0].toNewHampshireX().equals(p37_S)) {
                return false;
            }
            final String p38_S = "(((((((A:0.2):0.2):0.3):0.4):0.5):0.6):0.7):0.8";
            final Phylogeny[] p38 = factory.create(p38_S, new NHXParser());
            if (!p38[0].toNewHampshireX().equals(p38_S)) {
                return false;
            }
            final String p39_S = "(((B,((((A:0.2):0.2):0.3):0.4):0.5):0.6):0.7):0.8";
            final Phylogeny[] p39 = factory.create(p39_S, new NHXParser());
            if (!p39[0].toNewHampshireX().equals(p39_S)) {
                return false;
            }
            final String p40_S = "(A,B,C)";
            final Phylogeny[] p40 = factory.create(p40_S, new NHXParser());
            if (!p40[0].toNewHampshireX().equals(p40_S)) {
                return false;
            }
            final String p41_S = "(A,B,C,D,E,F,G,H,I,J,K)";
            final Phylogeny[] p41 = factory.create(p41_S, new NHXParser());
            if (!p41[0].toNewHampshireX().equals(p41_S)) {
                return false;
            }
            final String p42_S = "(A,B,(X,Y,Z),D,E,F,G,H,I,J,K)";
            final Phylogeny[] p42 = factory.create(p42_S, new NHXParser());
            if (!p42[0].toNewHampshireX().equals(p42_S)) {
                return false;
            }
            final String p43_S = "(A,B,C,(AA,BB,CC,(CCC,DDD,EEE,(FFFF,GGGG)x)y,DD,EE,FF,GG,HH),D,E,(EE,FF),F,G,H,(((((5)4)3)2)1),I,J,K,L,M,N,O,P,Q,R,S,T,U,V,W,X,(XX,(YY)),Y,Z)";
            final Phylogeny[] p43 = factory.create(p43_S, new NHXParser());
            if (!p43[0].toNewHampshireX().equals(p43_S)) {
                return false;
            }
            final String p44_S = "(((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)))";
            final Phylogeny[] p44 = factory.create(p44_S, new NHXParser());
            if (!p44[0].toNewHampshireX().equals(p44_S)) {
                return false;
            }
            final String p45_S = "((((((((((A))))))))),(((((((((B))))))))),(((((((((C))))))))))";
            final Phylogeny[] p45 = factory.create(p45_S, new NHXParser());
            if (!p45[0].toNewHampshireX().equals(p45_S)) {
                return false;
            }
            final String p46_S = "";
            final Phylogeny[] p46 = factory.create(p46_S, new NHXParser());
            if (p46.length != 0) {
                return false;
            }
            final Phylogeny p47 = factory.create(new StringBuffer("((A,B)ab:2[0.44],C)").toString(),
                    new NHXParser())[0];
            if (!isEqual(0.44, p47.getNode("ab").getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p48 = factory.create(new StringBuffer("((A,B)ab:2[88],C)").toString(),
                    new NHXParser())[0];
            if (!isEqual(88, p48.getNode("ab").getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p49 = factory
                    .create(new StringBuffer("((A,B)a[comment:a,b;(a)]b:2[0.44][comment(a,b,b);],C)").toString(),
                            new NHXParser())[0];
            if (!isEqual(0.44, p49.getNode("ab").getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p50 = factory.create(new StringBuffer("((\"A\",B)ab:2[88],C)").toString(),
                    new NHXParser())[0];
            if (p50.getNode("A") == null) {
                return false;
            }
            if (!p50.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS)
                    .equals("((A,B)ab:2.0[88],C);")) {
                return false;
            }
            if (!p50.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.NONE).equals("((A,B)ab:2.0,C);")) {
                return false;
            }
            if (!p50.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.AS_INTERNAL_NODE_NAMES)
                    .equals("((A,B)88:2.0,C);")) {
                return false;
            }
            final Phylogeny p51 = factory.create(new StringBuffer("((\"A(A\",B)ab:2[88],C)").toString(),
                    new NHXParser())[0];
            if (p51.getNode("A(A") == null) {
                return false;
            }
            final Phylogeny p52 = factory.create(new StringBuffer("(('A(A',B)ab:2[88],C)").toString(),
                    new NHXParser())[0];
            if (p52.getNode("A(A") == null) {
                return false;
            }
            final Phylogeny p53 = factory
                    .create(new StringBuffer("(('A(A',\"B (x (a' ,b) f(x);\"[com])[ment]ab:2[88],C)").toString(),
                            new NHXParser())[0];
            if (p53.getNode("B (x (a' ,b) f(x);") == null) {
                return false;
            }
            final Phylogeny p54 = factory.create(new StringBuffer("((A,B):[88],C)").toString(),
                    new NHXParser())[0];
            if (p54.getNode("A") == null) {
                return false;
            }
            if (!p54.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS)
                    .equals("((A,B)[88],C);")) {
                return false;
            }
            final Phylogeny p55 = factory
                    .create(new StringBuffer("((\"lcl|HPV32_L1.:1  s\":0.195593,\"lcl|HPV30_L1.1|;a\":0.114237):0.0359322,\"lcl|HPV56_L1.1|,d\":0.0727412,\"lcl|HPV66_L1.1x\":0.0798012);")
                            .toString(), new NHXParser())[0];
            if (!p55.toNewHampshire()
                    .equals("(('lcl|HPV32_L1.:1 s':0.195593,'lcl|HPV30_L1.1|;a':0.114237):0.0359322,'lcl|HPV56_L1.1|,d':0.0727412,lcl|HPV66_L1.1x:0.0798012);")) {
                System.out.println(p55.toNewHampshire());
                return false;
            }
            final Phylogeny p56 = factory
                    .create(new StringBuffer("((\"lcl|HPV32_L1.:1      s\":0.195593,\"lcl|HPV30_L1.1|;a\":0.114\n237):0.0359322,\"lcl|HPV56_L1.1|,d\":0.0727412,\"lcl|HPV66_L1.1:x\":0.0798012);")
                            .toString(), new NHXParser())[0];
            if (!p56.toNewHampshire()
                    .equals("(('lcl|HPV32_L1.:1 s':0.195593,'lcl|HPV30_L1.1|;a':0.114237):0.0359322,'lcl|HPV56_L1.1|,d':0.0727412,'lcl|HPV66_L1.1:x':0.0798012);")) {
                System.out.println(p56.toNewHampshire());
                return false;
            }
            final Phylogeny p57 = factory
                    .create(new StringBuffer("((\"lcl|HPV32_L1.:1      s\":0.195593,\"lcl|HPV30_L1.1|;a\":0.114\n237):0.0359322,\"lcl|HPV56_L1.1|,d\":0.0727412,\"lcl|HPV66_L1.1:x\":0.0798012);")
                            .toString(), new NHXParser())[0];
            if (!p57.toNewHampshire()
                    .equals("(('lcl|HPV32_L1.:1 s':0.195593,'lcl|HPV30_L1.1|;a':0.114237):0.0359322,'lcl|HPV56_L1.1|,d':0.0727412,'lcl|HPV66_L1.1:x':0.0798012);")) {
                System.out.println(p56.toNewHampshire());
                return false;
            }
            final String s58 = "('Homo \"man\" sapiens:1',\"Homo 'man' sapiens;\")';root \"1_ )';";
            final Phylogeny p58 = factory.create(s58, new NHXParser())[0];
            if (!p58.toNewHampshire().equals(s58)) {
                System.out.println(p58.toNewHampshire());
                return false;
            }
            final String s59 = "('Homo \"man sapiens:1',\"Homo 'man sapiens\")\"root; '1_ )\";";
            final Phylogeny p59 = factory.create(s59, new NHXParser())[0];
            if (!p59.toNewHampshire().equals(s59)) {
                System.out.println(p59.toNewHampshire());
                return false;
            }
            final String s60 = "('\" ;,:\":\"',\"'abc def' g's_\",'=:0.45+,.:%~`!@#$%^&*()_-+={} | ;,');";
            final Phylogeny p60 = factory.create(s60, new NHXParser())[0];
            if (!p60.toNewHampshire().equals(s60)) {
                System.out.println(p60.toNewHampshire());
                return false;
            }
            final String s61 = "('H[omo] \"man\" sapiens:1',\"H[omo] 'man' sapiens;\",H[omo] sapiens)';root \"1_ )';";
            final Phylogeny p61 = factory.create(s61, new NHXParser())[0];
            if (!p61.toNewHampshire()
                    .equals("('H{omo} \"man\" sapiens:1',\"H{omo} 'man' sapiens;\",Hsapiens)';root \"1_ )';")) {
                System.out.println(p61.toNewHampshire());
                return false;
            }
            final String s62 = "(1[&type=\"X\",size=123,subtree=(1,2);]:0.003,2[&type=\"(X,Y:3)\"]:0.004)[&type=\"(X,Y)\"]:0.0;";
            final Phylogeny p62 = factory.create(s62, new NHXParser())[0];
            if (!p62.toNewHampshire().equals("(1:0.003,2:0.004):0.0;")) {
                System.out.println(p62.toNewHampshire());
                return false;
            }
            final String s63 = "(1:0.003[&type=\"X\",size=123,subtree=(1,2);],2:0.004[&type=\"(X,Y:3)\"]):0.0[&type=\"(X,Y)\"];";
            final Phylogeny p63 = factory.create(s63, new NHXParser())[0];
            if (!p63.toNewHampshire().equals("(1:0.003,2:0.004):0.0;")) {
                System.out.println("=" + p63.toNewHampshire());
                return false;
            }
            final String s64 = "((1,2):[95.5],3);";
            final Phylogeny p64 = factory.create(s64, new NHXParser())[0];
            if (!p64.toNewHampshireX().equals("((1,2)[&&NHX:B=95.5],3)")) {
                System.out.println(p64.toNewHampshireX());
                return false;
            }
            final String s65 = "((1:0.1,2:0.2):0.3[10.2],3);";
            final Phylogeny p65 = factory.create(s65, new NHXParser())[0];
            if (!p65.toNewHampshireX().equals("((1:0.1,2:0.2):0.3[&&NHX:B=10.2],3)")) {
                System.out.println(p65.toNewHampshireX());
                return false;
            }
            final Phylogeny p66 = factory.create("((A,B)ab:2[0.44],C)", new NHXParser())[0];
            if (!isEqual(0.44, p66.getNode("ab").getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p67 = factory.create("((A,B):2[0.67],C)", new NHXParser())[0];
            if (!isEqual(0.67, p67.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p68 = factory.create("((A,B):[0.68],C)", new NHXParser())[0];
            if (!isEqual(0.68, p68.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p69 = factory.create("((A,B)[0.69],C)", new NHXParser())[0];
            if (!isEqual(0.69, p69.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p70 = factory.create("((A,B)[+0.7],C)", new NHXParser())[0];
            if (!isEqual(0.7, p70.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p71 = factory.create("((A,B)[-0.71],C)", new NHXParser())[0];
            if (!isEqual(-0.71, p71.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p72 = factory.create("((A,B)[],C)", new NHXParser())[0];
            if (!p72.toNewHampshireX().equals("((A,B),C)")) {
                return false;
            }
            final Phylogeny p73 = factory.create("((A,B)[12x],C)", new NHXParser())[0];
            if (!p73.toNewHampshireX().equals("((A,B),C)")) {
                return false;
            }
            final Phylogeny p74 = factory.create("((A,B)[12+],C)", new NHXParser())[0];
            if (!p74.toNewHampshireX().equals("((A,B),C)")) {
                return false;
            }
            final Phylogeny p75 = factory.create("((A,B)ab[222]:3,C)", new NHXParser())[0];
            if (!isEqual(222, p75.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p76 = factory.create("((A,B)[100]:12,C)", new NHXParser())[0];
            if (!isEqual(100, p76.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p77 = factory.create("((A,B)abcde:13[77],C)", new NHXParser())[0];
            if (!isEqual(77, p77.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final Phylogeny p78 = factory.create("((A,B):14[0],C)", new NHXParser())[0];
            if (!isEqual(0, p78.getNode("A").getParent().getBranchData().getConfidence(0).getValue())) {
                return false;
            }
            final String the_one = "((((((a,b)ab:3.0[2],c):12.0[100],(d,e)de)abcde:13.0[2],f):14.0[0]):0.0[0]):0.0[0];";
            final Phylogeny p79 = factory
                    .create("((((((a,b)ab[2]:3,c)[100]:12,(d,e)de)abcde:13[2],f):14[0]):0[0])[0]:0;",
                            new NHXParser())[0];
            final String str79 = p79.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS);
            if (!str79.equals(the_one)) {
                System.out.println(str79);
                return false;
            }
            final Phylogeny p80 = factory
                    .create("((((((a[a)],b[12])ab[2]:3,c)[+100]:12,(d,e)de[12d,)])ab[]c[]de:13[2],f):14[0]):0[0])[0]:0;",
                            new NHXParser())[0];
            final String str80 = p80.toNewHampshire(NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS);
            if (!str80.equals(the_one)) {
                System.out.println(str80);
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHParsingSpecialChars() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final String i0 = "(A!+=~QWERTY!@#$%^&*-,€‚ƒ„…†‡ˆ‰Š‹ŒŽ‘’“”•–—˜˜˜™š›œžŸ¡¢£¤¥¦§¨©ª«¬®¯°±¹²³´µ¶·¸º»¼¿À÷þÿ)";
            final Phylogeny p0 = factory.create(i0, new NHXParser())[0];
            if (!p0.toNewHampshireX().equals(i0)) {
                System.out.println();
                System.out.println(p0.toNewHampshireX());
                System.out.println(i0);
                return false;
            }
            final String i1 = "(हिंदी,한글,ไทย,'Tiếng Việt',ひらがなカタカナ漢字,繁體字,русский)";
            final Phylogeny p1 = factory.create(i1, new NHXParser())[0];
            if (!p1.toNewHampshireX().equals(i1)) {
                System.out.println();
                System.out.println(p1.toNewHampshireX());
                System.out.println(i1);
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHParsingIter() {
        try {
            final String p0_str = "(A,B);";
            final NHXParser p = new NHXParser();
            p.setSource(p0_str);
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p0 = p.next();
            if (!p0.toNewHampshire().equals(p0_str)) {
                System.out.println(p0.toNewHampshire());
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p00_str = "(A,B)root;";
            p.setSource(p00_str);
            final Phylogeny p00 = p.next();
            if (!p00.toNewHampshire().equals(p00_str)) {
                System.out.println(p00.toNewHampshire());
                return false;
            }
            //
            final String p000_str = "A;";
            p.setSource(p000_str);
            final Phylogeny p000 = p.next();
            if (!p000.toNewHampshire().equals(p000_str)) {
                System.out.println(p000.toNewHampshire());
                return false;
            }
            //
            final String p0000_str = "A";
            p.setSource(p0000_str);
            final Phylogeny p0000 = p.next();
            if (!p0000.toNewHampshire().equals("A;")) {
                System.out.println(p0000.toNewHampshire());
                return false;
            }
            //
            p.setSource("(A)");
            final Phylogeny p00000 = p.next();
            if (!p00000.toNewHampshire().equals("(A);")) {
                System.out.println(p00000.toNewHampshire());
                return false;
            }
            //
            final String p1_str = "(A,B)(C,D)(E,F)(G,H)";
            p.setSource(p1_str);
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p1_0 = p.next();
            if (!p1_0.toNewHampshire().equals("(A,B);")) {
                System.out.println(p1_0.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p1_1 = p.next();
            if (!p1_1.toNewHampshire().equals("(C,D);")) {
                System.out.println("(C,D) != " + p1_1.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p1_2 = p.next();
            if (!p1_2.toNewHampshire().equals("(E,F);")) {
                System.out.println("(E,F) != " + p1_2.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p1_3 = p.next();
            if (!p1_3.toNewHampshire().equals("(G,H);")) {
                System.out.println("(G,H) != " + p1_3.toNewHampshire());
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p2_str = "((1,2,3),B);(C,D) (E,F)root;(G,H); ;(X)";
            p.setSource(p2_str);
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p2_0 = p.next();
            if (!p2_0.toNewHampshire().equals("((1,2,3),B);")) {
                System.out.println(p2_0.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p2_1 = p.next();
            if (!p2_1.toNewHampshire().equals("(C,D);")) {
                System.out.println("(C,D) != " + p2_1.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p2_2 = p.next();
            if (!p2_2.toNewHampshire().equals("(E,F)root;")) {
                System.out.println("(E,F)root != " + p2_2.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p2_3 = p.next();
            if (!p2_3.toNewHampshire().equals("(G,H);")) {
                System.out.println("(G,H) != " + p2_3.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p2_4 = p.next();
            if (!p2_4.toNewHampshire().equals("(X);")) {
                System.out.println("(X) != " + p2_4.toNewHampshire());
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            ////
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            p2_0 = p.next();
            if (!p2_0.toNewHampshire().equals("((1,2,3),B);")) {
                System.out.println(p2_0.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            p2_1 = p.next();
            if (!p2_1.toNewHampshire().equals("(C,D);")) {
                System.out.println("(C,D) != " + p2_1.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            p2_2 = p.next();
            if (!p2_2.toNewHampshire().equals("(E,F)root;")) {
                System.out.println("(E,F)root != " + p2_2.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            p2_3 = p.next();
            if (!p2_3.toNewHampshire().equals("(G,H);")) {
                System.out.println("(G,H) != " + p2_3.toNewHampshire());
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            p2_4 = p.next();
            if (!p2_4.toNewHampshire().equals("(X);")) {
                System.out.println("(X) != " + p2_4.toNewHampshire());
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p3_str = "((A,B),C)abc";
            p.setSource(p3_str);
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p3_0 = p.next();
            if (!p3_0.toNewHampshire().equals("((A,B),C)abc;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p4_str = "((A,B)ab,C)abc";
            p.setSource(p4_str);
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p4_0 = p.next();
            if (!p4_0.toNewHampshire().equals("((A,B)ab,C)abc;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p5_str = "(((A,B)ab,C)abc,D)abcd";
            p.setSource(p5_str);
            if (!p.hasNext()) {
                return false;
            }
            final Phylogeny p5_0 = p.next();
            if (!p5_0.toNewHampshire().equals("(((A,B)ab,C)abc,D)abcd;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p6_str = "(A,(B,(C,(D,E)de)cde)bcde)abcde";
            p.setSource(p6_str);
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p6_0 = p.next();
            if (!p6_0.toNewHampshire().equals("(A,(B,(C,(D,E)de)cde)bcde)abcde;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            p6_0 = p.next();
            if (!p6_0.toNewHampshire().equals("(A,(B,(C,(D,E)de)cde)bcde)abcde;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p7_str = "((((A,B)ab,C)abc,D)abcd,E)abcde";
            p.setSource(p7_str);
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p7_0 = p.next();
            if (!p7_0.toNewHampshire().equals("((((A,B)ab,C)abc,D)abcd,E)abcde;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            p7_0 = p.next();
            if (!p7_0.toNewHampshire().equals("((((A,B)ab,C)abc,D)abcd,E)abcde;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p8_str = "((((A,B)ab,C)abc,D)abcd,E)abcde ((((a,b)ab,c)abc,d)abcd,e)abcde";
            p.setSource(p8_str);
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p8_0 = p.next();
            if (!p8_0.toNewHampshire().equals("((((A,B)ab,C)abc,D)abcd,E)abcde;")) {
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p8_1 = p.next();
            if (!p8_1.toNewHampshire().equals("((((a,b)ab,c)abc,d)abcd,e)abcde;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            p8_0 = p.next();
            if (!p8_0.toNewHampshire().equals("((((A,B)ab,C)abc,D)abcd,E)abcde;")) {
                return false;
            }
            if (!p.hasNext()) {
                return false;
            }
            p8_1 = p.next();
            if (!p8_1.toNewHampshire().equals("((((a,b)ab,c)abc,d)abcd,e)abcde;")) {
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            p.reset();
            //
            p.setSource("");
            if (p.hasNext()) {
                return false;
            }
            //
            p.setSource(new File(Test.PATH_TO_TEST_DATA + "phylogeny27.nhx"));
            if (!p.hasNext()) {
                return false;
            }
            Phylogeny p_27 = p.next();
            if (!p_27.toNewHampshireX().equals("((((A,B)ab,C)abc,D)abcd,E)abcde")) {
                System.out.println(p_27.toNewHampshireX());
                System.exit(-1);
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            p.reset();
            if (!p.hasNext()) {
                return false;
            }
            p_27 = p.next();
            if (!p_27.toNewHampshireX().equals("((((A,B)ab,C)abc,D)abcd,E)abcde")) {
                System.out.println(p_27.toNewHampshireX());
                System.exit(-1);
                return false;
            }
            if (p.hasNext()) {
                return false;
            }
            if (p.next() != null) {
                return false;
            }
            //
            final String p30_str = "(A,B);(C,D)";
            final NHXParser p30 = new NHXParser();
            p30.setSource(p30_str);
            if (!p30.hasNext()) {
                return false;
            }
            Phylogeny phy30 = p30.next();
            if (!phy30.toNewHampshire().equals("(A,B);")) {
                System.out.println(phy30.toNewHampshire());
                return false;
            }
            if (!p30.hasNext()) {
                return false;
            }
            Phylogeny phy301 = p30.next();
            if (!phy301.toNewHampshire().equals("(C,D);")) {
                System.out.println(phy301.toNewHampshire());
                return false;
            }
            if (p30.hasNext()) {
                return false;
            }
            if (p30.hasNext()) {
                return false;
            }
            if (p30.next() != null) {
                return false;
            }
            if (p30.next() != null) {
                return false;
            }
            p30.reset();
            if (!p30.hasNext()) {
                return false;
            }
            phy30 = p30.next();
            if (!phy30.toNewHampshire().equals("(A,B);")) {
                System.out.println(phy30.toNewHampshire());
                return false;
            }
            if (!p30.hasNext()) {
                return false;
            }
            phy301 = p30.next();
            if (!phy301.toNewHampshire().equals("(C,D);")) {
                System.out.println(phy301.toNewHampshire());
                return false;
            }
            if (p30.hasNext()) {
                return false;
            }
            if (p30.hasNext()) {
                return false;
            }
            if (p30.next() != null) {
                return false;
            }
            if (p30.next() != null) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHXconversion() {
        try {
            final PhylogenyNode n1 = new PhylogenyNode();
            final PhylogenyNode n2 = PhylogenyNode.createInstanceFromNhxString("");
            final PhylogenyNode n3 = PhylogenyNode.createInstanceFromNhxString("n3");
            final PhylogenyNode n4 = PhylogenyNode.createInstanceFromNhxString("n4:0.01");
            final PhylogenyNode n5 = PhylogenyNode
                    .createInstanceFromNhxString("n5:0.1[&&NHX:S=Ecoli:E=1.1.1.1:D=Y:Co=Y:B=56:T=1]");
            final PhylogenyNode n6 = PhylogenyNode
                    .createInstanceFromNhxString("n6:0.000001[&&NHX:S=Ecoli:E=1.1.1.1:D=N:Co=N:B=100:T=1]");
            if (!n1.toNewHampshireX().equals("")) {
                return false;
            }
            if (!n2.toNewHampshireX().equals("")) {
                return false;
            }
            if (!n3.toNewHampshireX().equals("n3")) {
                return false;
            }
            if (!n4.toNewHampshireX().equals("n4:0.01")) {
                return false;
            }
            if (!n5.toNewHampshireX().equals("n5:0.1[&&NHX:T=1:S=Ecoli:D=Y:B=56]")) {
                return false;
            }
            if (!n6.toNewHampshireX().equals("n6:1.0E-6[&&NHX:T=1:S=Ecoli:D=N:B=100]")) {
                System.out.println(n6.toNewHampshireX());
                return false;
            }
            final PhylogenyNode n7 = new PhylogenyNode();
            n7.setName("   gks:dr-m4 \"    '    `@:[]sadq04 ");
            if (!n7.toNewHampshire(true, PhylogenyNode.NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS)
                    .equals("'gks:dr-m4 \" ` `@:[]sadq04'")) {
                System.out.println(n7
                        .toNewHampshire(true, PhylogenyNode.NH_CONVERSION_SUPPORT_VALUE_STYLE.IN_SQUARE_BRACKETS));
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHXNodeParsing() {
        try {
            final PhylogenyNode n1 = new PhylogenyNode();
            final PhylogenyNode n2 = PhylogenyNode.createInstanceFromNhxString("");
            final PhylogenyNode n3 = PhylogenyNode.createInstanceFromNhxString("n3");
            final PhylogenyNode n4 = PhylogenyNode.createInstanceFromNhxString("n4:0.01");
            final PhylogenyNode n5 = PhylogenyNode
                    .createInstanceFromNhxString("n5:0.1[&&NHX:S=Ecoli:E=1.1.1.1:D=Y:B=56:T=1:On=22:SOn=33:SNn=44:W=2:C=10.20.30:XN=S=tag1=value1=unit1:XN=S=tag3=value3=unit3]");
            if (!n3.getName().equals("n3")) {
                return false;
            }
            if (n3.getDistanceToParent() != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT) {
                return false;
            }
            if (n3.isDuplication()) {
                return false;
            }
            if (n3.isHasAssignedEvent()) {
                return false;
            }
            if (PhylogenyMethods.getBranchWidthValue(n3) != BranchWidth.BRANCH_WIDTH_DEFAULT_VALUE) {
                return false;
            }
            if (!n4.getName().equals("n4")) {
                return false;
            }
            if (n4.getDistanceToParent() != 0.01) {
                return false;
            }
            if (!n5.getName().equals("n5")) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(n5) != 56) {
                return false;
            }
            if (n5.getDistanceToParent() != 0.1) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n5).equals("Ecoli")) {
                return false;
            }
            if (!n5.isDuplication()) {
                return false;
            }
            if (!n5.isHasAssignedEvent()) {
                return false;
            }
            final PhylogenyNode n8 = PhylogenyNode
                    .createInstanceFromNhxString("ABCD_ECOLI/1-2:0.01",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n8.getName().equals("ABCD_ECOLI/1-2")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n8).equals("ECOLI")) {
                return false;
            }
            final PhylogenyNode n9 = PhylogenyNode
                    .createInstanceFromNhxString("ABCD_ECOLI/1-12:0.01",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n9.getName().equals("ABCD_ECOLI/1-12")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n9).equals("ECOLI")) {
                return false;
            }
            final PhylogenyNode n10 = PhylogenyNode
                    .createInstanceFromNhxString("n10.ECOLI", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n10.getName().equals("n10.ECOLI")) {
                return false;
            }
            final PhylogenyNode n20 = PhylogenyNode
                    .createInstanceFromNhxString("ABCD_ECOLI/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n20.getName().equals("ABCD_ECOLI/1-2")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n20).equals("ECOLI")) {
                return false;
            }
            final PhylogenyNode n20x = PhylogenyNode
                    .createInstanceFromNhxString("N20_ECOL1/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n20x.getName().equals("N20_ECOL1/1-2")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n20x).equals("ECOL1")) {
                return false;
            }
            final PhylogenyNode n20xx = PhylogenyNode
                    .createInstanceFromNhxString("N20_eCOL1/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n20xx.getName().equals("N20_eCOL1/1-2")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n20xx).length() > 0) {
                return false;
            }
            final PhylogenyNode n20xxx = PhylogenyNode
                    .createInstanceFromNhxString("n20_ecoli/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n20xxx.getName().equals("n20_ecoli/1-2")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n20xxx).length() > 0) {
                return false;
            }
            final PhylogenyNode n20xxxx = PhylogenyNode
                    .createInstanceFromNhxString("n20_Ecoli/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n20xxxx.getName().equals("n20_Ecoli/1-2")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n20xxxx).length() > 0) {
                return false;
            }
            final PhylogenyNode n21 = PhylogenyNode
                    .createInstanceFromNhxString("N21_PIG", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n21.getName().equals("N21_PIG")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n21).equals("PIG")) {
                return false;
            }
            final PhylogenyNode n21x = PhylogenyNode
                    .createInstanceFromNhxString("n21_PIG", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n21x.getName().equals("n21_PIG")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n21x).length() > 0) {
                return false;
            }
            final PhylogenyNode n22 = PhylogenyNode
                    .createInstanceFromNhxString("n22/PIG", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n22.getName().equals("n22/PIG")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n22).length() > 0) {
                return false;
            }
            final PhylogenyNode n23 = PhylogenyNode
                    .createInstanceFromNhxString("n23/PIG_1", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n23.getName().equals("n23/PIG_1")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n23).length() > 0) {
                return false;
            }
            final PhylogenyNode a = PhylogenyNode
                    .createInstanceFromNhxString("ABCD_ECOLI/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!a.getName().equals("ABCD_ECOLI/1-2")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(a).equals("ECOLI")) {
                return false;
            }
            final PhylogenyNode c1 = PhylogenyNode
                    .createInstanceFromNhxString("n10_BOVIN/1000-2000",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!c1.getName().equals("n10_BOVIN/1000-2000")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(c1).equals("BOVIN")) {
                return false;
            }
            final PhylogenyNode c2 = PhylogenyNode
                    .createInstanceFromNhxString("N10_Bovin_1/1000-2000",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!c2.getName().equals("N10_Bovin_1/1000-2000")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(c2).length() > 0) {
                return false;
            }
            final PhylogenyNode e3 = PhylogenyNode
                    .createInstanceFromNhxString("n10_RAT~", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!e3.getName().equals("n10_RAT~")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(e3).equals("RAT")) {
                return false;
            }
            final PhylogenyNode n11 = PhylogenyNode
                    .createInstanceFromNhxString("N111111_ECOLI/1-2:0.4",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n11.getName().equals("N111111_ECOLI/1-2")) {
                return false;
            }
            if (n11.getDistanceToParent() != 0.4) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n11).equals("ECOLI")) {
                return false;
            }
            final PhylogenyNode n12 = PhylogenyNode
                    .createInstanceFromNhxString("N111111-ECOLI---/jdj:0.4",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n12.getName().equals("N111111-ECOLI---/jdj")) {
                return false;
            }
            if (n12.getDistanceToParent() != 0.4) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n12).length() > 0) {
                return false;
            }
            final PhylogenyNode o = PhylogenyNode
                    .createInstanceFromNhxString("ABCD_MOUSE", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!o.getName().equals("ABCD_MOUSE")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(o).equals("MOUSE")) {
                return false;
            }
            if (n1.getName().compareTo("") != 0) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(n1) != Confidence.CONFIDENCE_DEFAULT_VALUE) {
                return false;
            }
            if (n1.getDistanceToParent() != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT) {
                return false;
            }
            if (n2.getName().compareTo("") != 0) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(n2) != Confidence.CONFIDENCE_DEFAULT_VALUE) {
                return false;
            }
            if (n2.getDistanceToParent() != PhylogenyDataUtil.BRANCH_LENGTH_DEFAULT) {
                return false;
            }
            final PhylogenyNode n00 = PhylogenyNode
                    .createInstanceFromNhxString("n7:0.000001[&&NHX:GN=gene_name:AC=accession123:S=Ecoli:D=N:Co=N:B=100:T=1]");
            if (!n00.getNodeData().getSequence().getName().equals("gene_name")) {
                return false;
            }
            if (!n00.getNodeData().getSequence().getAccession().getValue().equals("accession123")) {
                return false;
            }
            final PhylogenyNode nx = PhylogenyNode.createInstanceFromNhxString("n5:0.1[&&NHX:S=Ecoli:GN=gene_1]");
            if (!nx.getNodeData().getSequence().getName().equals("gene_1")) {
                return false;
            }
            final PhylogenyNode n13 = PhylogenyNode
                    .createInstanceFromNhxString("BLAH_12345/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n13.getName().equals("BLAH_12345/1-2")) {
                return false;
            }
            if (PhylogenyMethods.getSpecies(n13).equals("12345")) {
                return false;
            }
            if (!n13.getNodeData().getTaxonomy().getIdentifier().getValue().equals("12345")) {
                return false;
            }
            if (!n13.getNodeData().getTaxonomy().getIdentifier().getProvider().equals("uniprot")) {
                return false;
            }
            final PhylogenyNode n14 = PhylogenyNode
                    .createInstanceFromNhxString("BLA1_9QX45/1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n14.getName().equals("BLA1_9QX45/1-2")) {
                return false;
            }
            if (!PhylogenyMethods.getSpecies(n14).equals("9QX45")) {
                return false;
            }
            final PhylogenyNode n15 = PhylogenyNode
                    .createInstanceFromNhxString("something_wicked[123]",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n15.getName().equals("something_wicked")) {
                return false;
            }
            if (n15.getBranchData().getNumberOfConfidences() != 1) {
                return false;
            }
            if (!isEqual(n15.getBranchData().getConfidence(0).getValue(), 123)) {
                return false;
            }
            final PhylogenyNode n16 = PhylogenyNode
                    .createInstanceFromNhxString("something_wicked2[9]",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n16.getName().equals("something_wicked2")) {
                return false;
            }
            if (n16.getBranchData().getNumberOfConfidences() != 1) {
                return false;
            }
            if (!isEqual(n16.getBranchData().getConfidence(0).getValue(), 9)) {
                return false;
            }
            final PhylogenyNode n17 = PhylogenyNode
                    .createInstanceFromNhxString("something_wicked3[a]",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!n17.getName().equals("something_wicked3")) {
                return false;
            }
            if (n17.getBranchData().getNumberOfConfidences() != 0) {
                return false;
            }
            final PhylogenyNode n18 = PhylogenyNode
                    .createInstanceFromNhxString(":0.5[91]", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (!isEqual(n18.getDistanceToParent(), 0.5)) {
                return false;
            }
            if (n18.getBranchData().getNumberOfConfidences() != 1) {
                return false;
            }
            if (!isEqual(n18.getBranchData().getConfidence(0).getValue(), 91)) {
                return false;
            }
            final PhylogenyNode n19 = PhylogenyNode
                    .createInstanceFromNhxString("BLAH_1-roejojoej",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n19.getNodeData().getTaxonomy().getIdentifier().getValue().equals("1")) {
                return false;
            }
            if (!n19.getNodeData().getTaxonomy().getIdentifier().getProvider().equals("uniprot")) {
                return false;
            }
            final PhylogenyNode n30 = PhylogenyNode
                    .createInstanceFromNhxString("BLAH_1234567-roejojoej",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n30.getNodeData().getTaxonomy().getIdentifier().getValue().equals("1234567")) {
                return false;
            }
            if (!n30.getNodeData().getTaxonomy().getIdentifier().getProvider().equals("uniprot")) {
                return false;
            }
            final PhylogenyNode n31 = PhylogenyNode
                    .createInstanceFromNhxString("BLAH_12345678-roejojoej",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n31.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n32 = PhylogenyNode
                    .createInstanceFromNhxString("sd_12345678", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n32.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n40 = PhylogenyNode
                    .createInstanceFromNhxString("BCL2_12345", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n40.getNodeData().getTaxonomy().getIdentifier().getValue().equals("12345")) {
                return false;
            }
            final PhylogenyNode n41 = PhylogenyNode
                    .createInstanceFromNhxString("12345", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n41.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n42 = PhylogenyNode
                    .createInstanceFromNhxString("12345", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_STRICT);
            if (n42.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n43 = PhylogenyNode.createInstanceFromNhxString("12345",
                    NHXParser.TAXONOMY_EXTRACTION.NO);
            if (n43.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n44 = PhylogenyNode
                    .createInstanceFromNhxString("12345~1-2", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n44.getNodeData().isHasTaxonomy()) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHXNodeParsing2() {
        try {
            final PhylogenyNode n0_0 = PhylogenyNode.createInstanceFromNhxString("n0:[ignore me 123]:1E-3",
                    NHXParser.TAXONOMY_EXTRACTION.NO,
                    true,
                    true);
            if (!n0_0.getName().equals("n0")) {
                return false;
            }
            if (!isEqual(n0_0.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n0_1 = PhylogenyNode.createInstanceFromNhxString("n0[ignore me 123]:1E-3",
                    NHXParser.TAXONOMY_EXTRACTION.NO,
                    true,
                    true);
            if (!n0_1.getName().equals("n0")) {
                return false;
            }
            if (!isEqual(n0_1.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n0_2 = PhylogenyNode.createInstanceFromNhxString("n0:1E-3[ignore me 123]",
                    NHXParser.TAXONOMY_EXTRACTION.NO,
                    true,
                    true);
            if (!n0_2.getName().equals("n0")) {
                return false;
            }
            if (!isEqual(n0_2.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n0_3 = PhylogenyNode.createInstanceFromNhxString("n0:1E-3:[ignore me 123]",
                    NHXParser.TAXONOMY_EXTRACTION.NO,
                    true,
                    true);
            if (!n0_3.getName().equals("n0")) {
                return false;
            }
            if (!isEqual(n0_3.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n0_4 = PhylogenyNode.createInstanceFromNhxString("n0:0.001:[ignore me 123]",
                    NHXParser.TAXONOMY_EXTRACTION.NO,
                    true,
                    true);
            if (!n0_4.getName().equals("n0")) {
                return false;
            }
            if (!isEqual(n0_4.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n1_0 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada[&!color=#FFFFFF]",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_0.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (n1_0.getBranchData().getBranchColor().getValue().getGreen() != 255) {
                return false;
            }
            final PhylogenyNode n1_1 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada[&!color=#FFFFFF]:0.001",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_1.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (n1_1.getBranchData().getBranchColor().getValue().getGreen() != 255) {
                return false;
            }
            if (!isEqual(n1_1.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n1_2 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada:0.001[&!color=#FFFFFF]",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_2.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (n1_2.getBranchData().getBranchColor().getValue().getGreen() != 255) {
                return false;
            }
            if (!isEqual(n1_2.getDistanceToParent(), 0.001)) {
                return false;
            }
            final PhylogenyNode n1_3 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada:1e-3[&bootstrap=69,&!color=#FFFFFF]",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_3.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (n1_3.getBranchData().getBranchColor().getValue().getGreen() != 255) {
                return false;
            }
            if (!isEqual(n1_3.getDistanceToParent(), 0.001)) {
                return false;
            }
            if (!isEqual(n1_3.getBranchData().getConfidence(0).getValue(), 69)) {
                return false;
            }
            if (!n1_3.getBranchData().getConfidence(0).getType().equals("bootstrap")) {
                return false;
            }
            final PhylogenyNode n1_4 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada[&bootstrap=69,&!colour=#FFFFFF]:1e-3",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_4.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (n1_4.getBranchData().getBranchColor().getValue().getGreen() != 255) {
                return false;
            }
            if (!isEqual(n1_4.getDistanceToParent(), 0.001)) {
                return false;
            }
            if (!isEqual(n1_4.getBranchData().getConfidence(0).getValue(), 69)) {
                return false;
            }
            if (!n1_4.getBranchData().getConfidence(0).getType().equals("bootstrap")) {
                return false;
            }
            final PhylogenyNode n1_5 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada:1e-3[69.0]",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_5.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (!isEqual(n1_5.getDistanceToParent(), 0.001)) {
                return false;
            }
            if (!isEqual(n1_5.getBranchData().getConfidence(0).getValue(), 69)) {
                return false;
            }
            final PhylogenyNode n1_6 = PhylogenyNode
                    .createInstanceFromNhxString("xyz|A/American_duck/NH/00321/|Duck|Canada[&prob=0.9500000000000000e+00,prob_stddev=0.1100000000000000e+00]:1e-3",
                            NHXParser.TAXONOMY_EXTRACTION.NO,
                            true,
                            true);
            if (!n1_6.getName().equals("xyz|A/American duck/NH/00321/|Duck|Canada")) {
                return false;
            }
            if (!isEqual(n1_6.getDistanceToParent(), 0.001)) {
                return false;
            }
            if (!isEqual(n1_6.getBranchData().getConfidence(0).getStandardDeviation(), 0.11)) {
                return false;
            }
            if (!isEqual(n1_6.getBranchData().getConfidence(0).getValue(), 0.95)) {
                return false;
            }
            if (!n1_6.getBranchData().getConfidence(0).getType().equals("posterior probability")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNHXParsing() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p1 = factory.create("(A     [&&NHX:S=a_species],B1[&&NHX:S=b_species])",
                    new NHXParser())[0];
            if (!p1.toNewHampshireX().equals("(A[&&NHX:S=a_species],B1[&&NHX:S=b_species])")) {
                return false;
            }
            final String p2_S = "(((((((A:0.2[&&NHX:S=qwerty]):0.2[&&NHX:S=uiop]):0.3[&&NHX:S=asdf]):0.4[&&NHX:S=zxc]):0.5[&&NHX:S=a]):0.6[&&NHX:S=asd]):0.7[&&NHX:S=za]):0.8[&&NHX:S=zaq]";
            final Phylogeny[] p2 = factory.create(p2_S, new NHXParser());
            if (!p2[0].toNewHampshireX().equals(p2_S)) {
                return false;
            }
            final String p2b_S = "(((((((A:0.2[&NHX:S=qw,erty]):0.2[&:S=u(io)p]):0.3[&NHX:S=asdf]):0.4[S=zxc]):0.5[]):0.6[&&NH:S=asd]):0.7[&&HX:S=za]):0.8[&&:S=zaq]";
            final Phylogeny[] p2b = factory.create(p2b_S, new NHXParser());
            if (!p2b[0].toNewHampshireX().equals("(((((((A:0.2[&&NHX:S=qw,erty]):0.2[&&NHX:S=u(io)p]):0.3[&&NHX:S=asdf]):0.4):0.5):0.6[&&NHX:S=asd]):0.7[&&NHX:S=za]):0.8[&&NHX:S=zaq]")) {
                System.out.println(p2b[0].toNewHampshireX());
                return false;
            }
            final Phylogeny[] p3 = factory
                    .create("[  comment&&NHX,())))](((((((A:0.2[&&NHX:S=qwerty]):0.2[&&NHX:S=uiop]):0.3[&&NHX:S=asdf]):0.4[&&NHX:S=zxc]):0.5[&&NHX:S=a]):0.6[&&NHX:S=asd]):0.7[&&NHX:S=za]):0.8[&&NHX:S=zaq]",
                            new NHXParser());
            if (!p3[0].toNewHampshireX().equals(p2_S)) {
                return false;
            }
            final Phylogeny[] p4 = factory
                    .create("(((((((A:0.2[&&NHX:S=qwerty]):0.2[&&NHX:S=uiop]):0.3[&&NHX:S=asdf]):0.4[&&NHX:S=zxc]):0.5[&&NHX:S=a]):0.6[&&NHX:S=asd]):0.7[&&NHX:S=za]):0.8[&&NHX:S=zaq][comment(]",
                            new NHXParser());
            if (!p4[0].toNewHampshireX().equals(p2_S)) {
                return false;
            }
            final Phylogeny[] p5 = factory
                    .create("[]  (  [][ ][   ]  ([((( &&NHXcomment only![[[[[[]([]((((A:0.2[&&NHX:S=q[comment )))]werty][,,,,))]):0.2[&&NHX:S=uiop]):0.3[&&NHX:S=a[comment,,))]sdf])[comment(((]:0.4[&&NHX:S=zxc][comment(((][comment(((]):0.5[&&NHX:S=a]):0.6[&&NHX:S=a[comment(((]sd]):0.7[&&NHX:S=za]):0.8[&&NHX:S=zaq][comment(((]",
                            new NHXParser());
            if (!p5[0].toNewHampshireX().equals(p2_S)) {
                return false;
            }
            final String p6_S_C = "(A[][][][1][22][333][4444][55555][666666][&&NHX:S=Aspecies],B[))],C,(AA,BB,CC,(CCC,DDD,EEE,[comment](FFFF,GGGG)x)y,D[comment]D,EE,FF,GG,HH),D,E,(EE,FF),F,G,H,(((((5)4)3)2)1),I,J,K,L,M,N,O,P,Q,R,S,T,U,V,W,X,(XX,(YY)),Y,Z)";
            final String p6_S_WO_C = "(A[&&NHX:S=Aspecies],B,C,(AA,BB,CC,(CCC,DDD,EEE,(FFFF,GGGG)x)y,DD,EE,FF,GG,HH),D,E,(EE,FF),F,G,H,(((((5)4)3)2)1),I,J,K,L,M,N,O,P,Q,R,S,T,U,V,W,X,(XX,(YY)),Y,Z)";
            final Phylogeny[] p6 = factory.create(p6_S_C, new NHXParser());
            if (!p6[0].toNewHampshireX().equals(p6_S_WO_C)) {
                return false;
            }
            final String p7_S_C = "(((A [&&NHX:S=species_a], B [&&NHX:S=Vstorri] , C   , D),(A,B,C,D[comment])[],[c][]([xxx]A[comment],[comment]B[comment][comment],[comment][comment]C[comment][comment],[comment][comment]D[comment][comment])[comment][comment],[comment]   [comment](A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C[comment][comment][comment][comment][comment]    [comment],D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),[comment][comment]((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)))";
            final String p7_S_WO_C = "(((A[&&NHX:S=species_a],B[&&NHX:S=Vstorri],C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)),((A,B,C,D),(A,B,C,D),(A,B,C,D),(A,B,C,D)))";
            final Phylogeny[] p7 = factory.create(p7_S_C, new NHXParser());
            if (!p7[0].toNewHampshireX().equals(p7_S_WO_C)) {
                return false;
            }
            final String p8_S_C = "[cmt](((([]([))))))](((((A[&&NHX:S= [a comment] a])))))))[too many comments!:)])),(((((((((B[&&NHX[ a comment in a bad place]:S   =b])))))[] []   )))),(((((((((C[&&NHX:S=c])   ))[,,, ])))))))";
            final String p8_S_WO_C = "((((((((((A[&&NHX:S=a]))))))))),(((((((((B[&&NHX:S=b]))))))))),(((((((((C[&&NHX:S=c]))))))))))";
            final Phylogeny[] p8 = factory.create(p8_S_C, new NHXParser());
            if (!p8[0].toNewHampshireX().equals(p8_S_WO_C)) {
                return false;
            }
            final Phylogeny p9 = factory.create("((A:0.2,B:0.3):0.5[91],C:0.1)root:0.1[100]", new NHXParser())[0];
            if (!p9.toNewHampshireX().equals("((A:0.2,B:0.3):0.5[&&NHX:B=91],C:0.1)root:0.1[&&NHX:B=100]")) {
                return false;
            }
            final Phylogeny p10 = factory
                    .create(" [79]   ( (A [co mment] :0 .2[comment],B:0.3[com])[com ment]: 0. 5 \t[ 9 1 ][ comment],C: 0.1)[comment]root:0.1[100] [comment]",
                            new NHXParser())[0];
            if (!p10.toNewHampshireX().equals("((A:0.2,B:0.3):0.5[&&NHX:B=91],C:0.1)root:0.1[&&NHX:B=100]")) {
                return false;
            }
            final Phylogeny p11 = factory
                    .create(" [79]   ( ('A: \" ' [co mment] :0 .2[comment],B:0.3[com])[com ment]: 0. 5 \t[ 9 1 ][ comment],C: 0.1)[comment]root:0.1[100] [comment]",
                            new NHXParser())[0];
            if (!p11.toNewHampshireX().equals("(('A: \"':0.2,B:0.3):0.5[&&NHX:B=91],C:0.1)root:0.1[&&NHX:B=100]")) {
                return false;
            }
            final Phylogeny p12 = factory.create("((A:0.2,B:0.3):0.5[&&NHX:B=91],C:0.1)root:0.1[&&NHX:B=100]",
                    new NHXParser())[0];
            if (!p12.toNewHampshireX().equals("((A:0.2,B:0.3):0.5[&&NHX:B=91],C:0.1)root:0.1[&&NHX:B=100]")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private final static String MB_ANNOTATED = "(1[&prob=0.9500000000000000e+00,prob_stddev=0.1100000000000000e+00,"
            + "prob_range={1.000000000000000e+00,1.000000000000000e+00},prob(percent)=\"100\","
            + "prob+-sd=\"100+-0\"]:4.129000000000000e-02[&length_mean=4.153987461671767e-02,"
            + "length_median=4.129000000000000e-02,length_95%HPD={3.217800000000000e-02,"
            + "5.026800000000000e-02}],2[&prob=0.810000000000000e+00,prob_stddev=0.000000000000000e+00,"
            + "prob_range={1.000000000000000e+00,1.000000000000000e+00},prob(percent)=\"100\","
            + "prob+-sd=\"100+-0\"]:6.375699999999999e-02[&length_mean=6.395210411945065e-02,"
            + "length_median=6.375699999999999e-02,length_95%HPD={5.388600000000000e-02,"
            + "7.369400000000000e-02}])";

    private static boolean testNHXParsingMB() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p1 = factory.create(MB_ANNOTATED, new NHXParser())[0];
            if (!isEqual(p1.getNode("1").getDistanceToParent(), 4.129e-02)) {
                return false;
            }
            if (!isEqual(p1.getNode("1").getBranchData().getConfidence(0).getValue(), 0.9500000000000000e+00)) {
                return false;
            }
            if (!isEqual(p1.getNode("1").getBranchData().getConfidence(0).getStandardDeviation(),
                    0.1100000000000000e+00)) {
                return false;
            }
            if (!isEqual(p1.getNode("2").getDistanceToParent(), 6.375699999999999e-02)) {
                return false;
            }
            if (!isEqual(p1.getNode("2").getBranchData().getConfidence(0).getValue(), 0.810000000000000e+00)) {
                return false;
            }
            final Phylogeny p2 = factory
                    .create("(1[something_else(?)s,prob=0.9500000000000000e+00{}(((,p)rob_stddev=0.110000000000e+00,"
                            + "prob_range={1.000000000000000e+00,1.000000000000000e+00},prob(percent)=\"100\","
                            + "prob+-sd=\"100+-0\"]:4.129000000000000e-02[&length_mean=4.153987461671767e-02,"
                            + "length_median=4.129000000000000e-02,length_95%HPD={3.217800000000000e-02,"
                            + "5.026800000000000e-02}],2[&prob=0.810000000000000e+00,prob_stddev=0.000000000000000e+00,"
                            + "prob_range={1.000000000000000e+00,1.000000000000000e+00},prob(percent)=\"100\","
                            + "prob+-sd=\"100+-0\"]:6.375699999999999e-02[&length_mean=6.395210411945065e-02,"
                            + "length_median=6.375699999999999e-02,length_95%HPD={5.388600000000000e-02,"
                            + "7.369400000000000e-02}])", new NHXParser())[0];
            if (p2.getNode("1") == null) {
                return false;
            }
            if (p2.getNode("2") == null) {
                return false;
            }
            // The same MrBayes text with the bracket-annotation option ON: every group is read, the literal length
            // between the two groups is THE length, and the fields the regexes never reached are data.
            final NHXParser p3p = new NHXParser();
            p3p.setParseBeastStyleExtendedTags(true);
            final Phylogeny p3 = factory.create(MB_ANNOTATED, p3p)[0];
            if (!isEqual(p3.getNode("1").getDistanceToParent(), 4.129e-02)) {
                return false;
            }
            if (p3.getNode("1").getBranchData().getNumberOfConfidences() != 1) {
                return false;
            }
            if (!isEqual(p3.getNode("1").getBranchData().getConfidence(0).getValue(), 0.95)) {
                return false;
            }
            if (!isEqual(p3.getNode("1").getBranchData().getConfidence(0).getStandardDeviation(), 0.11)) {
                return false;
            }
            if (!p3.getNode("1").getBranchData().getConfidence(0).getType().equals("posterior probability")) {
                return false;
            }
            if (!isEqual(p3.getNode("2").getDistanceToParent(), 6.375699999999999e-02)) {
                return false;
            }
            if (!isEqual(p3.getNode("2").getBranchData().getConfidence(0).getValue(), 0.81)) {
                return false;
            }
            final String[] mb_refs = {"beast:prob_range", "beast:prob_percent", "beast:prob_sd", "beast:length_mean",
                    "beast:length_median", "beast:length_95_HPD"};
            for (final String mb_ref : mb_refs) {
                if (p3.getNode("1").getNodeData().getProperties().getProperties(mb_ref).size() != 1) {
                    return false;
                }
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            System.exit(-1);
            return false;
        }
        return true;
    }

    private static boolean testNHXParsingQuotes() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final NHXParser p = new NHXParser();
            final Phylogeny[] phylogenies_0 = factory.create(new File(Test.PATH_TO_TEST_DATA + "quotes.nhx"), p);
            if (phylogenies_0.length != 5) {
                return false;
            }
            final Phylogeny phy = phylogenies_0[4];
            if (phy.getNumberOfExternalNodes() != 7) {
                return false;
            }
            if (phy.getNodes("a name in double quotes from tree ((a,b),c)").size() != 1) {
                return false;
            }
            if (phy.getNodes("charles darwin 'origin of species'").size() != 1) {
                return false;
            }
            if (!phy.getNodes("charles darwin 'origin of species'").get(0).getNodeData().getTaxonomy()
                    .getScientificName().equals("hsapiens")) {
                return false;
            }
            if (phy.getNodes("shouldbetogether single quotes").size() != 1) {
                return false;
            }
            if (phy.getNodes("'single quotes' inside double quotes").size() != 1) {
                return false;
            }
            if (phy.getNodes("\"double quotes\" inside single quotes").size() != 1) {
                return false;
            }
            if (phy.getNodes("noquotes").size() != 1) {
                return false;
            }
            if (phy.getNodes("A ( B C '").size() != 1) {
                return false;
            }
            final NHXParser p1p = new NHXParser();
            p1p.setIgnoreQuotes(true);
            final Phylogeny p1 = factory.create("(\"A\",'B1')", p1p)[0];
            if (!p1.toNewHampshire().equals("(A,B1);")) {
                return false;
            }
            final NHXParser p2p = new NHXParser();
            p1p.setIgnoreQuotes(false);
            final Phylogeny p2 = factory.create("(\"A\",'B1')", p2p)[0];
            if (!p2.toNewHampshire().equals("(A,B1);")) {
                return false;
            }
            final NHXParser p3p = new NHXParser();
            p3p.setIgnoreQuotes(false);
            final Phylogeny p3 = factory.create("(\"A)\",'B1')", p3p)[0];
            if (!p3.toNewHampshire().equals("('A)',B1);")) {
                return false;
            }
            final NHXParser p4p = new NHXParser();
            p4p.setIgnoreQuotes(false);
            final Phylogeny p4 = factory.create("(\"A)\",'B(),; x')", p4p)[0];
            if (!p4.toNewHampshire().equals("('A)','B(),; x');")) {
                return false;
            }
            final Phylogeny p10 = factory
                    .create(" [79]   ( (\"A \n\tB \" [co mment] :0 .2[comment],'B':0.3[com])[com ment]: 0. 5 \t[ 9 1 ][ comment],'C (or D?\\//;,))': 0.1)[comment]'\nroot is here (cool,  was! ) ':0.1[100] [comment]",
                            new NHXParser())[0];
            final String p10_clean_str = "(('A B':0.2,B:0.3):0.5[&&NHX:B=91],'C (or D?\\//;,))':0.1)'root is here (cool, was! )':0.1[&&NHX:B=100]";
            if (!p10.toNewHampshireX().equals(p10_clean_str)) {
                return false;
            }
            final Phylogeny p11 = factory.create(p10.toNewHampshireX(), new NHXParser())[0];
            if (!p11.toNewHampshireX().equals(p10_clean_str)) {
                return false;
            }
            final Phylogeny p12 = factory
                    .create(" [79]   ( (\"A \n\tB \" [[][] :0 .2[comment][\t&\t&\n N\tH\tX:S=mo\tnkey !],'\tB\t\b\t\n\f\rB B ':0.0\b3[])\t[com ment]: 0. 5 \t[ 9 1 ][ \ncomment],'C\t (or D?\\//;,))': 0.\b1)[comment]'\nroot \tis here (cool, \b\t\n\f\r was! ) ':0.1[100] [comment]",
                            new NHXParser())[0];
            final String p12_clean_str = "(('A B':0.2[&&NHX:S=monkey!],'BB B':0.03):0.5[&&NHX:B=91],'C (or D?\\//;,))':0.1)'root is here (cool, was! )':0.1[&&NHX:B=100]";
            if (!p12.toNewHampshireX().equals(p12_clean_str)) {
                return false;
            }
            final Phylogeny p13 = factory.create(p12.toNewHampshireX(), new NHXParser())[0];
            if (!p13.toNewHampshireX().equals(p12_clean_str)) {
                return false;
            }
            final String p12_clean_str_nh = "(('A B':0.2,'BB B':0.03):0.5,'C (or D?\\//;,))':0.1)'root is here (cool, was! )':0.1;";
            if (!p13.toNewHampshire().equals(p12_clean_str_nh)) {
                return false;
            }
            final Phylogeny p14 = factory.create(p13.toNewHampshire(), new NHXParser())[0];
            if (!p14.toNewHampshire().equals(p12_clean_str_nh)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testNodeRemoval() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((a)b)", new NHXParser())[0];
            PhylogenyMethods.removeNode(t0.getNode("b"), t0);
            if (!t0.toNewHampshire().equals("(a);")) {
                return false;
            }
            final Phylogeny t1 = factory.create("((a:2)b:4)", new NHXParser())[0];
            PhylogenyMethods.removeNode(t1.getNode("b"), t1);
            if (!t1.toNewHampshire().equals("(a:6.0);")) {
                return false;
            }
            final Phylogeny t2 = factory.create("((a,b),c)", new NHXParser())[0];
            PhylogenyMethods.removeNode(t2.getNode("b"), t2);
            if (!t2.toNewHampshire().equals("((a),c);")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPhylogenyBranch() {
        try {
            final PhylogenyNode a1 = PhylogenyNode.createInstanceFromNhxString("a");
            final PhylogenyNode b1 = PhylogenyNode.createInstanceFromNhxString("b");
            final PhylogenyBranch a1b1 = new PhylogenyBranch(a1, b1);
            final PhylogenyBranch b1a1 = new PhylogenyBranch(b1, a1);
            if (!a1b1.equals(a1b1)) {
                return false;
            }
            if (!a1b1.equals(b1a1)) {
                return false;
            }
            if (!b1a1.equals(a1b1)) {
                return false;
            }
            final PhylogenyBranch a1_b1 = new PhylogenyBranch(a1, b1, true);
            final PhylogenyBranch b1_a1 = new PhylogenyBranch(b1, a1, true);
            final PhylogenyBranch a1_b1_ = new PhylogenyBranch(a1, b1, false);
            if (a1_b1.equals(b1_a1)) {
                return false;
            }
            if (a1_b1.equals(a1_b1_)) {
                return false;
            }
            final PhylogenyBranch b1_a1_ = new PhylogenyBranch(b1, a1, false);
            if (!a1_b1.equals(b1_a1_)) {
                return false;
            }
            if (a1_b1_.equals(b1_a1_)) {
                return false;
            }
            if (!a1_b1_.equals(b1_a1)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPhyloXMLparsingOfDistributionElement() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            PhyloXmlParser xml_parser = null;
            try {
                xml_parser = PhyloXmlParser.createPhyloXmlParserXsdValidating();
            } catch (final Exception e) {
                // Do nothing -- means were not running from jar.
            }
            if (xml_parser == null) {
                xml_parser = PhyloXmlParser.createPhyloXmlParser();
                if (USE_LOCAL_PHYLOXML_SCHEMA) {
                    xml_parser.setValidateAgainstSchema(PHYLOXML_LOCAL_XSD);
                } else {
                    xml_parser.setValidateAgainstSchema(PHYLOXML_REMOTE_XSD);
                }
            }
            final Phylogeny[] phylogenies_0 = factory
                    .create(new File(Test.PATH_TO_TEST_DATA + "phyloxml_distribution.xml"), xml_parser);
            if (xml_parser.getErrorCount() > 0) {
                System.out.println(xml_parser.getErrorMessages().toString());
                return false;
            }
            if (phylogenies_0.length != 1) {
                return false;
            }
            final Phylogeny t1 = phylogenies_0[0];
            PhylogenyNode n = null;
            Distribution d = null;
            n = t1.getNode("root node");
            if (!n.getNodeData().isHasDistribution()) {
                return false;
            }
            if (n.getNodeData().getDistributions().size() != 1) {
                return false;
            }
            d = n.getNodeData().getDistribution();
            if (!d.getDesc().equals("Hirschweg 38")) {
                return false;
            }
            if (d.getPoints().size() != 1) {
                return false;
            }
            if (d.getPolygons() != null) {
                return false;
            }
            if (!d.getPoints().get(0).getAltitude().toString().equals("472")) {
                return false;
            }
            if (!d.getPoints().get(0).getAltiudeUnit().equals("m")) {
                return false;
            }
            if (!d.getPoints().get(0).getGeodeticDatum().equals("WGS84")) {
                return false;
            }
            if (!d.getPoints().get(0).getLatitude().toString().equals("47.48148427110029")) {
                return false;
            }
            if (!d.getPoints().get(0).getLongitude().toString().equals("8.768951296806335")) {
                return false;
            }
            n = t1.getNode("node a");
            if (!n.getNodeData().isHasDistribution()) {
                return false;
            }
            if (n.getNodeData().getDistributions().size() != 2) {
                return false;
            }
            d = n.getNodeData().getDistribution(1);
            if (!d.getDesc().equals("San Diego")) {
                return false;
            }
            if (d.getPoints().size() != 1) {
                return false;
            }
            if (d.getPolygons() != null) {
                return false;
            }
            if (!d.getPoints().get(0).getAltitude().toString().equals("104")) {
                return false;
            }
            if (!d.getPoints().get(0).getAltiudeUnit().equals("m")) {
                return false;
            }
            if (!d.getPoints().get(0).getGeodeticDatum().equals("WGS84")) {
                return false;
            }
            if (!d.getPoints().get(0).getLatitude().toString().equals("32.880933")) {
                return false;
            }
            if (!d.getPoints().get(0).getLongitude().toString().equals("-117.217543")) {
                return false;
            }
            n = t1.getNode("node bb");
            if (!n.getNodeData().isHasDistribution()) {
                return false;
            }
            if (n.getNodeData().getDistributions().size() != 1) {
                return false;
            }
            d = n.getNodeData().getDistribution(0);
            if (d.getPoints().size() != 3) {
                return false;
            }
            if (d.getPolygons().size() != 2) {
                return false;
            }
            if (!d.getPoints().get(0).getLatitude().toString().equals("1")) {
                return false;
            }
            if (!d.getPoints().get(0).getLongitude().toString().equals("2")) {
                return false;
            }
            if (!d.getPoints().get(1).getLatitude().toString().equals("3")) {
                return false;
            }
            if (!d.getPoints().get(1).getLongitude().toString().equals("4")) {
                return false;
            }
            if (!d.getPoints().get(2).getLatitude().toString().equals("5")) {
                return false;
            }
            if (!d.getPoints().get(2).getLongitude().toString().equals("6")) {
                return false;
            }
            Polygon p = d.getPolygons().get(0);
            if (p.getPoints().size() != 3) {
                return false;
            }
            if (!p.getPoints().get(0).getLatitude().toString().equals("0.1")) {
                return false;
            }
            if (!p.getPoints().get(0).getLongitude().toString().equals("0.2")) {
                return false;
            }
            if (!p.getPoints().get(0).getAltitude().toString().equals("10")) {
                return false;
            }
            if (!p.getPoints().get(2).getLatitude().toString().equals("0.5")) {
                return false;
            }
            if (!p.getPoints().get(2).getLongitude().toString().equals("0.6")) {
                return false;
            }
            if (!p.getPoints().get(2).getAltitude().toString().equals("30")) {
                return false;
            }
            p = d.getPolygons().get(1);
            if (p.getPoints().size() != 3) {
                return false;
            }
            if (!p.getPoints().get(0).getLatitude().toString().equals("1.49348902489947473")) {
                return false;
            }
            if (!p.getPoints().get(0).getLongitude().toString().equals("2.567489393947847492")) {
                return false;
            }
            if (!p.getPoints().get(0).getAltitude().toString().equals("10")) {
                return false;
            }
            // Roundtrip:
            final StringBuffer t1_sb = new StringBuffer(t1.toPhyloXML(0));
            final Phylogeny[] rt = factory.create(t1_sb, xml_parser);
            if (rt.length != 1) {
                return false;
            }
            final Phylogeny t1_rt = rt[0];
            n = t1_rt.getNode("root node");
            if (!n.getNodeData().isHasDistribution()) {
                return false;
            }
            if (n.getNodeData().getDistributions().size() != 1) {
                return false;
            }
            d = n.getNodeData().getDistribution();
            if (!d.getDesc().equals("Hirschweg 38")) {
                return false;
            }
            if (d.getPoints().size() != 1) {
                return false;
            }
            if (d.getPolygons() != null) {
                return false;
            }
            if (!d.getPoints().get(0).getAltitude().toString().equals("472")) {
                return false;
            }
            if (!d.getPoints().get(0).getAltiudeUnit().equals("m")) {
                return false;
            }
            if (!d.getPoints().get(0).getGeodeticDatum().equals("WGS84")) {
                return false;
            }
            if (!d.getPoints().get(0).getLatitude().toString().equals("47.48148427110029")) {
                return false;
            }
            if (!d.getPoints().get(0).getLongitude().toString().equals("8.768951296806335")) {
                return false;
            }
            n = t1_rt.getNode("node a");
            if (!n.getNodeData().isHasDistribution()) {
                return false;
            }
            if (n.getNodeData().getDistributions().size() != 2) {
                return false;
            }
            d = n.getNodeData().getDistribution(1);
            if (!d.getDesc().equals("San Diego")) {
                return false;
            }
            if (d.getPoints().size() != 1) {
                return false;
            }
            if (d.getPolygons() != null) {
                return false;
            }
            if (!d.getPoints().get(0).getAltitude().toString().equals("104")) {
                return false;
            }
            if (!d.getPoints().get(0).getAltiudeUnit().equals("m")) {
                return false;
            }
            if (!d.getPoints().get(0).getGeodeticDatum().equals("WGS84")) {
                return false;
            }
            if (!d.getPoints().get(0).getLatitude().toString().equals("32.880933")) {
                return false;
            }
            if (!d.getPoints().get(0).getLongitude().toString().equals("-117.217543")) {
                return false;
            }
            n = t1_rt.getNode("node bb");
            if (!n.getNodeData().isHasDistribution()) {
                return false;
            }
            if (n.getNodeData().getDistributions().size() != 1) {
                return false;
            }
            d = n.getNodeData().getDistribution(0);
            if (d.getPoints().size() != 3) {
                return false;
            }
            if (d.getPolygons().size() != 2) {
                return false;
            }
            if (!d.getPoints().get(0).getLatitude().toString().equals("1")) {
                return false;
            }
            if (!d.getPoints().get(0).getLongitude().toString().equals("2")) {
                return false;
            }
            if (!d.getPoints().get(1).getLatitude().toString().equals("3")) {
                return false;
            }
            if (!d.getPoints().get(1).getLongitude().toString().equals("4")) {
                return false;
            }
            if (!d.getPoints().get(2).getLatitude().toString().equals("5")) {
                return false;
            }
            if (!d.getPoints().get(2).getLongitude().toString().equals("6")) {
                return false;
            }
            p = d.getPolygons().get(0);
            if (p.getPoints().size() != 3) {
                return false;
            }
            if (!p.getPoints().get(0).getLatitude().toString().equals("0.1")) {
                return false;
            }
            if (!p.getPoints().get(0).getLongitude().toString().equals("0.2")) {
                return false;
            }
            if (!p.getPoints().get(0).getAltitude().toString().equals("10")) {
                return false;
            }
            if (!p.getPoints().get(2).getLatitude().toString().equals("0.5")) {
                return false;
            }
            if (!p.getPoints().get(2).getLongitude().toString().equals("0.6")) {
                return false;
            }
            if (!p.getPoints().get(2).getAltitude().toString().equals("30")) {
                return false;
            }
            p = d.getPolygons().get(1);
            if (p.getPoints().size() != 3) {
                return false;
            }
            if (!p.getPoints().get(0).getLatitude().toString().equals("1.49348902489947473")) {
                return false;
            }
            if (!p.getPoints().get(0).getLongitude().toString().equals("2.567489393947847492")) {
                return false;
            }
            if (!p.getPoints().get(0).getAltitude().toString().equals("10")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPostOrderIterator() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((A,B)ab,(C,D)cd)r", new NHXParser())[0];
            PhylogenyNodeIterator it0;
            for (it0 = t0.iteratorPostorder(); it0.hasNext(); ) {
                it0.next();
            }
            for (it0.reset(); it0.hasNext(); ) {
                it0.next();
            }
            final Phylogeny t1 = factory.create("(((A,B)ab,(C,D)cd)abcd,((E,F)ef,(G,H)gh)efgh)r",
                    new NHXParser())[0];
            final PhylogenyNodeIterator it = t1.iteratorPostorder();
            if (!it.next().getName().equals("A")) {
                return false;
            }
            if (!it.next().getName().equals("B")) {
                return false;
            }
            if (!it.next().getName().equals("ab")) {
                return false;
            }
            if (!it.next().getName().equals("C")) {
                return false;
            }
            if (!it.next().getName().equals("D")) {
                return false;
            }
            if (!it.next().getName().equals("cd")) {
                return false;
            }
            if (!it.next().getName().equals("abcd")) {
                return false;
            }
            if (!it.next().getName().equals("E")) {
                return false;
            }
            if (!it.next().getName().equals("F")) {
                return false;
            }
            if (!it.next().getName().equals("ef")) {
                return false;
            }
            if (!it.next().getName().equals("G")) {
                return false;
            }
            if (!it.next().getName().equals("H")) {
                return false;
            }
            if (!it.next().getName().equals("gh")) {
                return false;
            }
            if (!it.next().getName().equals("efgh")) {
                return false;
            }
            if (!it.next().getName().equals("r")) {
                return false;
            }
            if (it.hasNext()) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPreOrderIterator() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((A,B)ab,(C,D)cd)r", new NHXParser())[0];
            PhylogenyNodeIterator it0;
            for (it0 = t0.iteratorPreorder(); it0.hasNext(); ) {
                it0.next();
            }
            for (it0.reset(); it0.hasNext(); ) {
                it0.next();
            }
            PhylogenyNodeIterator it = t0.iteratorPreorder();
            if (!it.next().getName().equals("r")) {
                return false;
            }
            if (!it.next().getName().equals("ab")) {
                return false;
            }
            if (!it.next().getName().equals("A")) {
                return false;
            }
            if (!it.next().getName().equals("B")) {
                return false;
            }
            if (!it.next().getName().equals("cd")) {
                return false;
            }
            if (!it.next().getName().equals("C")) {
                return false;
            }
            if (!it.next().getName().equals("D")) {
                return false;
            }
            if (it.hasNext()) {
                return false;
            }
            final Phylogeny t1 = factory.create("(((A,B)ab,(C,D)cd)abcd,((E,F)ef,(G,H)gh)efgh)r",
                    new NHXParser())[0];
            it = t1.iteratorPreorder();
            if (!it.next().getName().equals("r")) {
                return false;
            }
            if (!it.next().getName().equals("abcd")) {
                return false;
            }
            if (!it.next().getName().equals("ab")) {
                return false;
            }
            if (!it.next().getName().equals("A")) {
                return false;
            }
            if (!it.next().getName().equals("B")) {
                return false;
            }
            if (!it.next().getName().equals("cd")) {
                return false;
            }
            if (!it.next().getName().equals("C")) {
                return false;
            }
            if (!it.next().getName().equals("D")) {
                return false;
            }
            if (!it.next().getName().equals("efgh")) {
                return false;
            }
            if (!it.next().getName().equals("ef")) {
                return false;
            }
            if (!it.next().getName().equals("E")) {
                return false;
            }
            if (!it.next().getName().equals("F")) {
                return false;
            }
            if (!it.next().getName().equals("gh")) {
                return false;
            }
            if (!it.next().getName().equals("G")) {
                return false;
            }
            if (!it.next().getName().equals("H")) {
                return false;
            }
            if (it.hasNext()) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPropertiesMap() {
        try {
            final PropertiesList pm = new PropertiesList();
            final Property p0 = new Property("dimensions:diameter", "1", "metric:mm", "xsd:decimal", AppliesTo.NODE);
            final Property p1 = new Property("dimensions:length", "2", "metric:mm", "xsd:decimal", AppliesTo.NODE);
            final Property p2 = new Property("something:else",
                    "?",
                    "improbable:research",
                    "xsd:decimal",
                    AppliesTo.NODE);
            pm.addProperty(p0);
            pm.addProperty(p1);
            pm.addProperty(p2);
            if (!pm.getProperties("dimensions:diameter").get(0).getValue().equals("1")) {
                return false;
            }
            if (!pm.getProperties("dimensions:length").get(0).getValue().equals("2")) {
                return false;
            }
            if (pm.getProperties().size() != 3) {
                return false;
            }
            if (pm.getPropertiesWithGivenReferencePrefix("dimensions").size() != 2) {
                return false;
            }
            if (pm.getPropertiesWithGivenReferencePrefix("something").size() != 1) {
                return false;
            }
            if (pm.getProperties().size() != 3) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testProteinId() {
        try {
            final ProteinId id1 = new ProteinId("a");
            final ProteinId id2 = new ProteinId("a");
            final ProteinId id3 = new ProteinId("A");
            final ProteinId id4 = new ProteinId("b");
            if (!id1.equals(id1)) {
                return false;
            }
            if (id1.getId().equals("x")) {
                return false;
            }
            if (id1.getId().equals(null)) {
                return false;
            }
            if (!id1.equals(id2)) {
                return false;
            }
            if (id1.equals(id3)) {
                return false;
            }
            if (id1.hashCode() != id1.hashCode()) {
                return false;
            }
            if (id1.hashCode() != id2.hashCode()) {
                return false;
            }
            if (id1.hashCode() == id3.hashCode()) {
                return false;
            }
            if (id1.compareTo(id1) != 0) {
                return false;
            }
            if (id1.compareTo(id2) != 0) {
                return false;
            }
            if (id1.compareTo(id3) != 0) {
                return false;
            }
            if (id1.compareTo(id4) >= 0) {
                return false;
            }
            if (id4.compareTo(id1) <= 0) {
                return false;
            }
            if (!id4.getId().equals("b")) {
                return false;
            }
            final ProteinId id5 = new ProteinId(" C ");
            if (!id5.getId().equals("C")) {
                return false;
            }
            if (id5.equals(id1)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testReIdMethods() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p = factory.create("((1,2)A,(((X,Y,Z)a,b)3)B,(4,5,6)C)r", new NHXParser())[0];
            final long count = PhylogenyNode.getNodeCount();
            p.levelOrderReID();
            if (p.getNode("r").getId() != count) {
                return false;
            }
            if (p.getNode("A").getId() != (count + 1)) {
                return false;
            }
            if (p.getNode("B").getId() != (count + 1)) {
                return false;
            }
            if (p.getNode("C").getId() != (count + 1)) {
                return false;
            }
            if (p.getNode("1").getId() != (count + 2)) {
                return false;
            }
            if (p.getNode("2").getId() != (count + 2)) {
                return false;
            }
            if (p.getNode("3").getId() != (count + 2)) {
                return false;
            }
            if (p.getNode("4").getId() != (count + 2)) {
                return false;
            }
            if (p.getNode("5").getId() != (count + 2)) {
                return false;
            }
            if (p.getNode("6").getId() != (count + 2)) {
                return false;
            }
            if (p.getNode("a").getId() != (count + 3)) {
                return false;
            }
            if (p.getNode("b").getId() != (count + 3)) {
                return false;
            }
            if (p.getNode("X").getId() != (count + 4)) {
                return false;
            }
            if (p.getNode("Y").getId() != (count + 4)) {
                return false;
            }
            if (p.getNode("Z").getId() != (count + 4)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testRerooting() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t1 = factory.create("((A:1,B:2)AB:1[&&NHX:B=55],(C:3,D:5)CD:3[&&NHX:B=10])ABCD:0.5",
                    new NHXParser())[0];
            if (!t1.isRooted()) {
                return false;
            }
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("CD"));
            t1.reRoot(t1.getNode("A"));
            t1.reRoot(t1.getNode("B"));
            t1.reRoot(t1.getNode("AB"));
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("C"));
            t1.reRoot(t1.getNode("CD"));
            t1.reRoot(t1.getNode("A"));
            t1.reRoot(t1.getNode("B"));
            t1.reRoot(t1.getNode("AB"));
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("C"));
            t1.reRoot(t1.getNode("A"));
            t1.reRoot(t1.getNode("B"));
            t1.reRoot(t1.getNode("AB"));
            t1.reRoot(t1.getNode("C"));
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("CD"));
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("A"));
            t1.reRoot(t1.getNode("B"));
            t1.reRoot(t1.getNode("AB"));
            t1.reRoot(t1.getNode("C"));
            t1.reRoot(t1.getNode("D"));
            t1.reRoot(t1.getNode("CD"));
            t1.reRoot(t1.getNode("D"));
            if (!isEqual(t1.getNode("A").getDistanceToParent(), 1)) {
                return false;
            }
            if (!isEqual(t1.getNode("B").getDistanceToParent(), 2)) {
                return false;
            }
            if (!isEqual(t1.getNode("C").getDistanceToParent(), 3)) {
                return false;
            }
            if (!isEqual(t1.getNode("D").getDistanceToParent(), 2.5)) {
                return false;
            }
            if (!isEqual(t1.getNode("CD").getDistanceToParent(), 2.5)) {
                return false;
            }
            if (!isEqual(t1.getNode("AB").getDistanceToParent(), 4)) {
                return false;
            }
            final Phylogeny t2 = factory.create("(((A:1,B:2)AB:10[&&NHX:B=55],C)ABC:3[&&NHX:B=33],D:5)ABCD:0.5",
                    new NHXParser())[0];
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("ABC"));
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("C"));
            t2.reRoot(t2.getNode("ABC"));
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("C"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("ABC"));
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("C"));
            t2.reRoot(t2.getNode("ABC"));
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("C"));
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("C"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("ABC"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("A"));
            t2.reRoot(t2.getNode("B"));
            t2.reRoot(t2.getNode("AB"));
            t2.reRoot(t2.getNode("C"));
            t2.reRoot(t2.getNode("D"));
            t2.reRoot(t2.getNode("ABC"));
            t2.reRoot(t2.getNode("D"));
            if (!isEqual(t2.getNode("AB").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("ABC").getBranchData().getConfidence(0).getValue(), 33)) {
                return false;
            }
            t2.reRoot(t2.getNode("ABC"));
            if (!isEqual(t2.getNode("AB").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("ABC").getBranchData().getConfidence(0).getValue(), 33)) {
                return false;
            }
            t2.reRoot(t2.getNode("AB"));
            if (!isEqual(t2.getNode("AB").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("ABC").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("D").getBranchData().getConfidence(0).getValue(), 33)) {
                return false;
            }
            t2.reRoot(t2.getNode("AB"));
            if (!isEqual(t2.getNode("AB").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("ABC").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("D").getBranchData().getConfidence(0).getValue(), 33)) {
                return false;
            }
            t2.reRoot(t2.getNode("D"));
            if (!isEqual(t2.getNode("AB").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("ABC").getBranchData().getConfidence(0).getValue(), 33)) {
                return false;
            }
            t2.reRoot(t2.getNode("ABC"));
            if (!isEqual(t2.getNode("AB").getBranchData().getConfidence(0).getValue(), 55)) {
                return false;
            }
            if (!isEqual(t2.getNode("ABC").getBranchData().getConfidence(0).getValue(), 33)) {
                return false;
            }
            final Phylogeny t3 = factory.create("(A[&&NHX:B=10],B[&&NHX:B=20],C[&&NHX:B=30],D[&&NHX:B=40])",
                    new NHXParser())[0];
            t3.reRoot(t3.getNode("B"));
            if (t3.getNode("B").getBranchData().getConfidence(0).getValue() != 20) {
                return false;
            }
            if (t3.getNode("A").getParent().getBranchData().getConfidence(0).getValue() != 20) {
                return false;
            }
            if (t3.getNode("A").getParent().getNumberOfDescendants() != 3) {
                return false;
            }
            t3.reRoot(t3.getNode("B"));
            if (t3.getNode("B").getBranchData().getConfidence(0).getValue() != 20) {
                return false;
            }
            if (t3.getNode("A").getParent().getBranchData().getConfidence(0).getValue() != 20) {
                return false;
            }
            if (t3.getNode("A").getParent().getNumberOfDescendants() != 3) {
                return false;
            }
            t3.reRoot(t3.getRoot());
            if (t3.getNode("B").getBranchData().getConfidence(0).getValue() != 20) {
                return false;
            }
            if (t3.getNode("A").getParent().getBranchData().getConfidence(0).getValue() != 20) {
                return false;
            }
            if (t3.getNode("A").getParent().getNumberOfDescendants() != 3) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testSDIse() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny species1 = factory.create("[&&NHX:S=yeast]", new NHXParser())[0];
            final Phylogeny gene1 = factory.create("(A1[&&NHX:S=yeast],A2[&&NHX:S=yeast])", new NHXParser())[0];
            gene1.setRooted(true);
            species1.setRooted(true);
            final SDI sdi = new SDI(gene1, species1);
            if (!gene1.getRoot().isDuplication()) {
                return false;
            }
            final Phylogeny species2 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=B]),[&&NHX:S=C]),[&&NHX:S=D]),([&&NHX:S=E],[&&NHX:S=F]))",
                            new NHXParser())[0];
            final Phylogeny gene2 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=B])ab,[&&NHX:S=C])abc,[&&NHX:S=D])abcd,([&&NHX:S=E],[&&NHX:S=F])ef)r",
                            new NHXParser())[0];
            species2.setRooted(true);
            gene2.setRooted(true);
            final SDI sdi2 = new SDI(gene2, species2);
            if (sdi2.getDuplicationsSum() != 0) {
                return false;
            }
            if (!gene2.getNode("ab").isSpeciation()) {
                return false;
            }
            if (!gene2.getNode("ab").isHasAssignedEvent()) {
                return false;
            }
            if (!gene2.getNode("abc").isSpeciation()) {
                return false;
            }
            if (!gene2.getNode("abc").isHasAssignedEvent()) {
                return false;
            }
            if (!gene2.getNode("r").isSpeciation()) {
                return false;
            }
            if (!gene2.getNode("r").isHasAssignedEvent()) {
                return false;
            }
            final Phylogeny species3 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=B]),[&&NHX:S=C]),[&&NHX:S=D]),([&&NHX:S=E],[&&NHX:S=F]))",
                            new NHXParser())[0];
            final Phylogeny gene3 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=A])aa,[&&NHX:S=C])abc,[&&NHX:S=D])abcd,([&&NHX:S=E],[&&NHX:S=F])ef)r",
                            new NHXParser())[0];
            species3.setRooted(true);
            gene3.setRooted(true);
            final SDI sdi3 = new SDI(gene3, species3);
            if (sdi3.getDuplicationsSum() != 1) {
                return false;
            }
            if (!gene3.getNode("aa").isDuplication()) {
                return false;
            }
            if (!gene3.getNode("aa").isHasAssignedEvent()) {
                return false;
            }
            final Phylogeny species4 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=B]),[&&NHX:S=C]),[&&NHX:S=D]),([&&NHX:S=E],[&&NHX:S=F]))",
                            new NHXParser())[0];
            final Phylogeny gene4 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=C])ac,[&&NHX:S=B])abc,[&&NHX:S=D])abcd,([&&NHX:S=E],[&&NHX:S=F])ef)r",
                            new NHXParser())[0];
            species4.setRooted(true);
            gene4.setRooted(true);
            final SDI sdi4 = new SDI(gene4, species4);
            if (sdi4.getDuplicationsSum() != 1) {
                return false;
            }
            if (!gene4.getNode("ac").isSpeciation()) {
                return false;
            }
            if (!gene4.getNode("abc").isDuplication()) {
                return false;
            }
            if (gene4.getNode("abcd").isDuplication()) {
                return false;
            }
            if (species4.getNumberOfExternalNodes() != 6) {
                return false;
            }
            if (gene4.getNumberOfExternalNodes() != 6) {
                return false;
            }
            final Phylogeny species5 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=B]),[&&NHX:S=C]),[&&NHX:S=D]),([&&NHX:S=E],[&&NHX:S=F]))",
                            new NHXParser())[0];
            final Phylogeny gene5 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=D])ad,[&&NHX:S=C])adc,[&&NHX:S=B])abcd,([&&NHX:S=E],[&&NHX:S=F])ef)r",
                            new NHXParser())[0];
            species5.setRooted(true);
            gene5.setRooted(true);
            final SDI sdi5 = new SDI(gene5, species5);
            if (sdi5.getDuplicationsSum() != 2) {
                return false;
            }
            if (!gene5.getNode("ad").isSpeciation()) {
                return false;
            }
            if (!gene5.getNode("adc").isDuplication()) {
                return false;
            }
            if (!gene5.getNode("abcd").isDuplication()) {
                return false;
            }
            if (species5.getNumberOfExternalNodes() != 6) {
                return false;
            }
            if (gene5.getNumberOfExternalNodes() != 6) {
                return false;
            }
            // Trees from Louxin Zhang 1997 "On a Mirkin-Muchnik-Smith
            // Conjecture for Comparing Molecular Phylogenies"
            // J. of Comput Bio. Vol. 4, No 2, pp.177-187
            final Phylogeny species6 = factory
                    .create("(((1:[&&NHX:S=1],5:[&&NHX:S=5])1-5,((4:[&&NHX:S=4],6:[&&NHX:S=6])4-6,2:[&&NHX:S=2])4-6-2)1-5-4-6-2,"
                                    + "((9:[&&NHX:S=9],3:[&&NHX:S=3])9-3,(8:[&&NHX:S=8],7:[&&NHX:S=7])8-7)9-3-8-7)",
                            new NHXParser())[0];
            final Phylogeny gene6 = factory
                    .create("(((1:0.1[&&NHX:S=1],2:0.1[&&NHX:S=2])1-2:0.1,3:0.1[&&NHX:S=3])1-2-3:0.1,"
                                    + "((4:0.1[&&NHX:S=4],(5:0.1[&&NHX:S=5],6:0.1[&&NHX:S=6])5-6:0.1)4-5-6:0.1,"
                                    + "(7:0.1[&&NHX:S=7],(8:0.1[&&NHX:S=8],9:0.1[&&NHX:S=9])8-9:0.1)7-8-9:0.1)4-5-6-7-8-9:0.1)r;",
                            new NHXParser())[0];
            species6.setRooted(true);
            gene6.setRooted(true);
            final SDI sdi6 = new SDI(gene6, species6);
            if (sdi6.getDuplicationsSum() != 3) {
                return false;
            }
            if (!gene6.getNode("r").isDuplication()) {
                return false;
            }
            if (!gene6.getNode("4-5-6").isDuplication()) {
                return false;
            }
            if (!gene6.getNode("7-8-9").isDuplication()) {
                return false;
            }
            if (!gene6.getNode("1-2").isSpeciation()) {
                return false;
            }
            if (!gene6.getNode("1-2-3").isSpeciation()) {
                return false;
            }
            if (!gene6.getNode("5-6").isSpeciation()) {
                return false;
            }
            if (!gene6.getNode("8-9").isSpeciation()) {
                return false;
            }
            if (!gene6.getNode("4-5-6-7-8-9").isSpeciation()) {
                return false;
            }
            sdi6.computeMappingCostL();
            if (sdi6.computeMappingCostL() != 17) {
                return false;
            }
            if (species6.getNumberOfExternalNodes() != 9) {
                return false;
            }
            if (gene6.getNumberOfExternalNodes() != 9) {
                return false;
            }
            final Phylogeny species7 = Test.createPhylogeny("(((((((" + "([&&NHX:S=a1],[&&NHX:S=a2]),"
                    + "([&&NHX:S=b1],[&&NHX:S=b2])" + "),[&&NHX:S=x]),(" + "([&&NHX:S=m1],[&&NHX:S=m2]),"
                    + "([&&NHX:S=n1],[&&NHX:S=n2])" + ")),(" + "([&&NHX:S=i1],[&&NHX:S=i2]),"
                    + "([&&NHX:S=j1],[&&NHX:S=j2])" + ")),(" + "([&&NHX:S=e1],[&&NHX:S=e2]),"
                    + "([&&NHX:S=f1],[&&NHX:S=f2])" + ")),[&&NHX:S=y]),[&&NHX:S=z])");
            species7.setRooted(true);
            final Phylogeny gene7_1 = Test
                    .createPhylogeny("((((((((a1[&&NHX:S=a1],a2[&&NHX:S=a2]),b1[&&NHX:S=b1]),x[&&NHX:S=x]),m1[&&NHX:S=m1]),i1[&&NHX:S=i1]),e1[&&NHX:S=e1]),y[&&NHX:S=y]),z[&&NHX:S=z])");
            gene7_1.setRooted(true);
            final SDI sdi7 = new SDI(gene7_1, species7);
            if (sdi7.getDuplicationsSum() != 0) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "a2").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "b1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "x").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "m1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "i1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "e1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "y").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_1, "a1", "z").isSpeciation()) {
                return false;
            }
            final Phylogeny gene7_2 = Test
                    .createPhylogeny("(((((((((a1[&&NHX:S=a1],a2[&&NHX:S=a2]),b1[&&NHX:S=b1]),x[&&NHX:S=x]),m1[&&NHX:S=m1]),i1[&&NHX:S=i1]),j2[&&NHX:S=j2]),e1[&&NHX:S=e1]),y[&&NHX:S=y]),z[&&NHX:S=z])");
            gene7_2.setRooted(true);
            final SDI sdi7_2 = new SDI(gene7_2, species7);
            if (sdi7_2.getDuplicationsSum() != 1) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "a2").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "b1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "x").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "m1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "i1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "j2").isDuplication()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "e1").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "y").isSpeciation()) {
                return false;
            }
            if (!Test.getEvent(gene7_2, "a1", "z").isSpeciation()) {
                return false;
            }
        } catch (final Exception e) {
            return false;
        }
        return true;
    }

    private static boolean testSDIunrooted() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p0 = factory.create("((((A,B)ab,(C1,C2)cc)abc,D)abcd,(E,F)ef)abcdef",
                    new NHXParser())[0];
            final List<PhylogenyBranch> l = SDIR.getBranchesInPreorder(p0);
            final Iterator<PhylogenyBranch> iter = l.iterator();
            PhylogenyBranch br = iter.next();
            if (!br.getFirstNode().getName().equals("abcd") && !br.getFirstNode().getName().equals("ef")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abcd") && !br.getSecondNode().getName().equals("ef")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("abcd") && !br.getFirstNode().getName().equals("abc")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abcd") && !br.getSecondNode().getName().equals("abc")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("abc") && !br.getFirstNode().getName().equals("ab")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abc") && !br.getSecondNode().getName().equals("ab")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("A")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("A")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("B")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("B")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("abc")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("abc")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("abc") && !br.getFirstNode().getName().equals("cc")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abc") && !br.getSecondNode().getName().equals("cc")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("C1") && !br.getFirstNode().getName().equals("cc")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("C1") && !br.getSecondNode().getName().equals("cc")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("C2") && !br.getFirstNode().getName().equals("cc")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("C2") && !br.getSecondNode().getName().equals("cc")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("abc") && !br.getFirstNode().getName().equals("cc")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abc") && !br.getSecondNode().getName().equals("cc")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("abc") && !br.getFirstNode().getName().equals("abcd")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abc") && !br.getSecondNode().getName().equals("abcd")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("abcd") && !br.getFirstNode().getName().equals("D")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("abcd") && !br.getSecondNode().getName().equals("D")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("ef") && !br.getFirstNode().getName().equals("abcd")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ef") && !br.getSecondNode().getName().equals("abcd")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("ef") && !br.getFirstNode().getName().equals("E")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ef") && !br.getSecondNode().getName().equals("E")) {
                return false;
            }
            br = iter.next();
            if (!br.getFirstNode().getName().equals("ef") && !br.getFirstNode().getName().equals("F")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ef") && !br.getSecondNode().getName().equals("F")) {
                return false;
            }
            if (iter.hasNext()) {
                return false;
            }
            final Phylogeny p1 = factory.create("(C,(A,B)ab)abc", new NHXParser())[0];
            final List<PhylogenyBranch> l1 = SDIR.getBranchesInPreorder(p1);
            final Iterator<PhylogenyBranch> iter1 = l1.iterator();
            br = iter1.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("C")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("C")) {
                return false;
            }
            br = iter1.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("A")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("A")) {
                return false;
            }
            br = iter1.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("B")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("B")) {
                return false;
            }
            if (iter1.hasNext()) {
                return false;
            }
            final Phylogeny p2 = factory.create("((A,B)ab,C)abc", new NHXParser())[0];
            final List<PhylogenyBranch> l2 = SDIR.getBranchesInPreorder(p2);
            final Iterator<PhylogenyBranch> iter2 = l2.iterator();
            br = iter2.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("C")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("C")) {
                return false;
            }
            br = iter2.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("A")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("A")) {
                return false;
            }
            br = iter2.next();
            if (!br.getFirstNode().getName().equals("ab") && !br.getFirstNode().getName().equals("B")) {
                return false;
            }
            if (!br.getSecondNode().getName().equals("ab") && !br.getSecondNode().getName().equals("B")) {
                return false;
            }
            if (iter2.hasNext()) {
                return false;
            }
            final Phylogeny species0 = factory
                    .create("(((([&&NHX:S=A],[&&NHX:S=B]),[&&NHX:S=C]),[&&NHX:S=D]),([&&NHX:S=E],[&&NHX:S=F]))",
                            new NHXParser())[0];
            final Phylogeny gene1 = factory
                    .create("(((((A:0.6[&&NHX:S=A],B:0.1[&&NHX:S=B])ab:0.1,C:0.1[&&NHX:S=C])abc:0.3,D:1.0[&&NHX:S=D])abcd:0.2,E:0.1[&&NHX:S=E])abcde:0.2,F:0.2[&&NHX:S=F])",
                            new NHXParser())[0];
            species0.setRooted(true);
            gene1.setRooted(true);
            final SDIR sdi_unrooted = new SDIR();
            sdi_unrooted.infer(gene1, species0, false, true, true, true, 10);
            if (sdi_unrooted.getCount() != 1) {
                return false;
            }
            if (sdi_unrooted.getMinimalDuplications() != 0) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalDiffInSubTreeHeights(), 0.4)) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalTreeHeight(), 1.0)) {
                return false;
            }
            if (sdi_unrooted.getMinimalMappingCost() != Integer.MAX_VALUE) {
                return false;
            }
            final Phylogeny gene2 = factory
                    .create("(((((A:2.6[&&NHX:S=A],B:0.1[&&NHX:S=B])ab:0.1,C:0.1[&&NHX:S=C])abc:0.3,D:1.0[&&NHX:S=D])abcd:0.2,E:0.1[&&NHX:S=E])abcde:0.2,F:0.2[&&NHX:S=F])",
                            new NHXParser())[0];
            gene2.setRooted(true);
            sdi_unrooted.infer(gene2, species0, false, false, true, true, 10);
            if (sdi_unrooted.getCount() != 1) {
                return false;
            }
            if (sdi_unrooted.getMinimalDuplications() != 3) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalDiffInSubTreeHeights(), 0.0)) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalTreeHeight(), 2.0)) {
                return false;
            }
            if (sdi_unrooted.getMinimalMappingCost() != Integer.MAX_VALUE) {
                return false;
            }
            final Phylogeny species6 = factory
                    .create("(((1:[&&NHX:S=1],5:[&&NHX:S=5])1-5,((4:[&&NHX:S=4],6:[&&NHX:S=6])4-6,2:[&&NHX:S=2])4-6-2)1-5-4-6-2,"
                                    + "((9:[&&NHX:S=9],3:[&&NHX:S=3])9-3,(8:[&&NHX:S=8],7:[&&NHX:S=7])8-7)9-3-8-7)",
                            new NHXParser())[0];
            final Phylogeny gene6 = factory
                    .create("((5:0.1[&&NHX:S=5],6:0.1[&&NHX:S=6])5-6:0.05[&&NHX:S=6],(4:0.1[&&NHX:S=4],"
                            + "(((1:0.1[&&NHX:S=1],2:0.1[&&NHX:S=2])1-2:0.1[&&NHX:S=2],3:0.25[&&NHX:S=3])1-2-3:0.2[&&NHX:S=2],"
                            + "(7:0.1[&&NHX:S=7],(8:0.1[&&NHX:S=8],"
                            + "9:0.1[&&NHX:S=9])8-9:0.1[&&NHX:S=9])7-8-9:0.1[&&NHX:S=8])"
                            + "4-5-6-7-8-9:0.1[&&NHX:S=5])4-5-6:0.05[&&NHX:S=5])", new NHXParser())[0];
            species6.setRooted(true);
            gene6.setRooted(true);
            Phylogeny[] p6 = sdi_unrooted.infer(gene6, species6, false, true, true, true, 10);
            if (sdi_unrooted.getCount() != 1) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalDiffInSubTreeHeights(), 0.0)) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalTreeHeight(), 0.375)) {
                return false;
            }
            if (sdi_unrooted.getMinimalDuplications() != 3) {
                return false;
            }
            if (sdi_unrooted.getMinimalMappingCost() != Integer.MAX_VALUE) {
                return false;
            }
            if (!p6[0].getRoot().isDuplication()) {
                return false;
            }
            if (!p6[0].getNode("4-5-6").isDuplication()) {
                return false;
            }
            if (!p6[0].getNode("7-8-9").isDuplication()) {
                return false;
            }
            if (p6[0].getNode("1-2").isDuplication()) {
                return false;
            }
            if (p6[0].getNode("1-2-3").isDuplication()) {
                return false;
            }
            if (p6[0].getNode("5-6").isDuplication()) {
                return false;
            }
            if (p6[0].getNode("8-9").isDuplication()) {
                return false;
            }
            if (p6[0].getNode("4-5-6-7-8-9").isDuplication()) {
                return false;
            }
            p6 = null;
            final Phylogeny species7 = factory
                    .create("(((1:[&&NHX:S=1],5:[&&NHX:S=5])1-5,((4:[&&NHX:S=4],6:[&&NHX:S=6])4-6,2:[&&NHX:S=2])4-6-2)1-5-4-6-2,"
                                    + "((9:[&&NHX:S=9],3:[&&NHX:S=3])9-3,(8:[&&NHX:S=8],7:[&&NHX:S=7])8-7)9-3-8-7)",
                            new NHXParser())[0];
            final Phylogeny gene7 = factory
                    .create("((5:0.1[&&NHX:S=5],6:0.1[&&NHX:S=6])5-6:0.05[&&NHX:S=6],(4:0.1[&&NHX:S=4],"
                            + "(((1:0.1[&&NHX:S=1],2:0.1[&&NHX:S=2])1-2:0.1[&&NHX:S=2],3:0.25[&&NHX:S=3])1-2-3:0.2[&&NHX:S=2],"
                            + "(7:0.1[&&NHX:S=7],(8:0.1[&&NHX:S=8],"
                            + "9:0.1[&&NHX:S=9])8-9:0.1[&&NHX:S=9])7-8-9:0.1[&&NHX:S=8])"
                            + "4-5-6-7-8-9:0.1[&&NHX:S=5])4-5-6:0.05[&&NHX:S=5])", new NHXParser())[0];
            species7.setRooted(true);
            gene7.setRooted(true);
            Phylogeny[] p7 = sdi_unrooted.infer(gene7, species7, true, true, true, true, 10);
            if (sdi_unrooted.getCount() != 1) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalDiffInSubTreeHeights(), 0.0)) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalTreeHeight(), 0.375)) {
                return false;
            }
            if (sdi_unrooted.getMinimalDuplications() != 3) {
                return false;
            }
            if (sdi_unrooted.getMinimalMappingCost() != 17) {
                return false;
            }
            if (!p7[0].getRoot().isDuplication()) {
                return false;
            }
            if (!p7[0].getNode("4-5-6").isDuplication()) {
                return false;
            }
            if (!p7[0].getNode("7-8-9").isDuplication()) {
                return false;
            }
            if (p7[0].getNode("1-2").isDuplication()) {
                return false;
            }
            if (p7[0].getNode("1-2-3").isDuplication()) {
                return false;
            }
            if (p7[0].getNode("5-6").isDuplication()) {
                return false;
            }
            if (p7[0].getNode("8-9").isDuplication()) {
                return false;
            }
            if (p7[0].getNode("4-5-6-7-8-9").isDuplication()) {
                return false;
            }
            p7 = null;
            final Phylogeny species8 = factory
                    .create("(((1:[&&NHX:S=1],5:[&&NHX:S=5])1-5,((4:[&&NHX:S=4],6:[&&NHX:S=6])4-6,2:[&&NHX:S=2])4-6-2)1-5-4-6-2,"
                                    + "((9:[&&NHX:S=9],3:[&&NHX:S=3])9-3,(8:[&&NHX:S=8],7:[&&NHX:S=7])8-7)9-3-8-7)",
                            new NHXParser())[0];
            final Phylogeny gene8 = factory
                    .create("((5:0.1[&&NHX:S=5],6:0.1[&&NHX:S=6])5-6:0.05[&&NHX:S=6],(4:0.1[&&NHX:S=4],"
                            + "(((1:0.1[&&NHX:S=1],2:0.1[&&NHX:S=2])1-2:0.1[&&NHX:S=2],3:0.25[&&NHX:S=3])1-2-3:0.2[&&NHX:S=2],"
                            + "(7:0.1[&&NHX:S=7],(8:0.1[&&NHX:S=8],"
                            + "9:0.1[&&NHX:S=9])8-9:0.1[&&NHX:S=9])7-8-9:0.1[&&NHX:S=8])"
                            + "4-5-6-7-8-9:0.1[&&NHX:S=5])4-5-6:0.05[&&NHX:S=5])", new NHXParser())[0];
            species8.setRooted(true);
            gene8.setRooted(true);
            Phylogeny[] p8 = sdi_unrooted.infer(gene8, species8, false, false, true, true, 10);
            if (sdi_unrooted.getCount() != 1) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalDiffInSubTreeHeights(), 0.0)) {
                return false;
            }
            if (!Test.isEqual(sdi_unrooted.getMinimalTreeHeight(), 0.375)) {
                return false;
            }
            if (sdi_unrooted.getMinimalDuplications() != 3) {
                return false;
            }
            if (sdi_unrooted.getMinimalMappingCost() != Integer.MAX_VALUE) {
                return false;
            }
            if (!p8[0].getRoot().isDuplication()) {
                return false;
            }
            if (!p8[0].getNode("4-5-6").isDuplication()) {
                return false;
            }
            if (!p8[0].getNode("7-8-9").isDuplication()) {
                return false;
            }
            if (p8[0].getNode("1-2").isDuplication()) {
                return false;
            }
            if (p8[0].getNode("1-2-3").isDuplication()) {
                return false;
            }
            if (p8[0].getNode("5-6").isDuplication()) {
                return false;
            }
            if (p8[0].getNode("8-9").isDuplication()) {
                return false;
            }
            if (p8[0].getNode("4-5-6-7-8-9").isDuplication()) {
                return false;
            }
            p8 = null;
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testSequenceIdParsing() {
        try {
            Accession id = SequenceAccessionTools.parseAccessorFromString("gb_ADF31344_segmented_worms_");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("ADF31344") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("segmented worms|gb_ADF31344");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("ADF31344") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("segmented worms gb_ADF31344 and more");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("ADF31344") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("gb_AAA96518_1");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("AAA96518") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("gb_EHB07727_1_rodents_");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("EHB07727") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("dbj_BAF37827_1_turtles_");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("BAF37827") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("emb_CAA73223_1_primates_");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("CAA73223") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   = " + id.getValue());
                    System.out.println("provider= " + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("mites|ref_XP_002434188_1");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("XP_002434188") || !id.getSource().equals("refseq")) {
                if (id != null) {
                    System.out.println("value   = " + id.getValue());
                    System.out.println("provider= " + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("mites_ref_XP_002434188_1_bla_XP_12345");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("XP_002434188") || !id.getSource().equals("refseq")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("P4A123");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("P4A123") || !id.getSource().equals("uniprot")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("XP_12345");
            if (id != null) {
                System.out.println("value   =" + id.getValue());
                System.out.println("provider=" + id.getSource());
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("N3B004Z009");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("N3B004Z009") || !id.getSource().equals("uniprot")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("A4CAA4ZBB9");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("A4CAA4ZBB9") || !id.getSource().equals("uniprot")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("ecoli_A4CAA4ZBB9_rt");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("A4CAA4ZBB9") || !id.getSource().equals("uniprot")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools.parseAccessorFromString("Q4CAA4ZBB9");
            if (id != null) {
                System.out.println("value   =" + id.getValue());
                System.out.println("provider=" + id.getSource());
                return false;
            }
            id = SequenceAccessionTools
                    .parseAccessorFromString("Human_herpesvirus_8|GK18|NA|NA|ORF74|YP_001129433.1");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("YP_001129433.1") || !id.getSource().equals("refseq")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools
                    .parseAccessorFromString("Human_herpesvirus_8|GK18|NA|NA|ORF74|YP_001129433|asx");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("YP_001129433") || !id.getSource().equals("refseq")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools
                    .parseAccessorFromString("Human_herpesvirus_8|KSHV_BAC36|NA|ORF21|core_gene_UL23_family_protein|ADQ57902.1");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("ADQ57902.1") || !id.getSource().equals("ncbi")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools
                    .parseAccessorFromString("Cowpox_virus|NP_619995.1|Brighton_Red|NA|Unknown|CPXV215_CDS|CPXV215_Protein");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("NP_619995.1") || !id.getSource().equals("refseq")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
            id = SequenceAccessionTools
                    .parseAccessorFromString("Myxoma_virus|NP_051873.1|Lausanne|NA|Unknown|m006R|M6");
            if ((id == null) || ForesterUtil.isEmpty(id.getValue()) || ForesterUtil.isEmpty(id.getSource())
                    || !id.getValue().equals("NP_051873.1") || !id.getSource().equals("refseq")) {
                if (id != null) {
                    System.out.println("value   =" + id.getValue());
                    System.out.println("provider=" + id.getSource());
                }
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testSequenceWriter() {
        try {
            final String n = ForesterUtil.LINE_SEPARATOR;
            if (!SequenceWriter.toFasta("name", "awes", 5).toString().equals(">name" + n + "awes")) {
                return false;
            }
            if (!SequenceWriter.toFasta("name", "awes", 4).toString().equals(">name" + n + "awes")) {
                return false;
            }
            if (!SequenceWriter.toFasta("name", "awes", 3).toString().equals(">name" + n + "awe" + n + "s")) {
                return false;
            }
            if (!SequenceWriter.toFasta("name", "awes", 2).toString().equals(">name" + n + "aw" + n + "es")) {
                return false;
            }
            if (!SequenceWriter.toFasta("name", "awes", 1).toString()
                    .equals(">name" + n + "a" + n + "w" + n + "e" + n + "s")) {
                return false;
            }
            if (!SequenceWriter.toFasta("name", "abcdefghij", 3).toString()
                    .equals(">name" + n + "abc" + n + "def" + n + "ghi" + n + "j")) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testSpecies() {
        try {
            final Species s1 = new BasicSpecies("a");
            final Species s2 = new BasicSpecies("a");
            final Species s3 = new BasicSpecies("A");
            final Species s4 = new BasicSpecies("b");
            if (!s1.equals(s1)) {
                return false;
            }
            if (s1.getSpeciesId().equals("x")) {
                return false;
            }
            if (s1.getSpeciesId().equals(null)) {
                return false;
            }
            if (!s1.equals(s2)) {
                return false;
            }
            if (s1.equals(s3)) {
                return false;
            }
            if (s1.hashCode() != s1.hashCode()) {
                return false;
            }
            if (s1.hashCode() != s2.hashCode()) {
                return false;
            }
            if (s1.hashCode() == s3.hashCode()) {
                return false;
            }
            if (s1.compareTo(s1) != 0) {
                return false;
            }
            if (s1.compareTo(s2) != 0) {
                return false;
            }
            if (s1.compareTo(s3) != 0) {
                return false;
            }
            if (s1.compareTo(s4) >= 0) {
                return false;
            }
            if (s4.compareTo(s1) <= 0) {
                return false;
            }
            if (!s4.getSpeciesId().equals("b")) {
                return false;
            }
            final Species s5 = new BasicSpecies(" C ");
            if (!s5.getSpeciesId().equals("C")) {
                return false;
            }
            if (s5.equals(s1)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testSplit() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p0 = factory.create("(((A,B,C),D),(E,(F,G)))R", new NHXParser())[0];
            final Set<PhylogenyNode> ex = new HashSet<>();
            ex.add(PhylogenyNode.createInstanceFromNhxString("A"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("B"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("C"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("D"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("E"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("F"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("G"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("X"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            final TreeSplitMatrix s0 = new TreeSplitMatrix(p0, false, ex);
            Set<PhylogenyNode> query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("X"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("Y"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testSplitStrict() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p0 = factory.create("(((A,B,C),D),(E,(F,G)))R", new NHXParser())[0];
            final Set<PhylogenyNode> ex = new HashSet<>();
            ex.add(PhylogenyNode.createInstanceFromNhxString("A"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("B"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("C"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("D"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("E"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("F"));
            ex.add(PhylogenyNode.createInstanceFromNhxString("G"));
            final TreeSplitMatrix s0 = new TreeSplitMatrix(p0, true, ex);
            Set<PhylogenyNode> query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            if (s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (!s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("C"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("F"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("B"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            if (s0.match(query_nodes)) {
                return false;
            }
            //
            query_nodes = new HashSet<>();
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("E"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("D"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("A"));
            query_nodes.add(PhylogenyNode.createInstanceFromNhxString("G"));
            if (s0.match(query_nodes)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testSubtreeDeletion() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t1 = factory.create("((A,B,C)abc,(D,E,F)def)r", new NHXParser())[0];
            t1.deleteSubtree(t1.getNode("A"), false);
            if (t1.getNumberOfExternalNodes() != 5) {
                return false;
            }
            t1.toNewHampshireX();
            t1.deleteSubtree(t1.getNode("E"), false);
            if (t1.getNumberOfExternalNodes() != 4) {
                return false;
            }
            t1.toNewHampshireX();
            t1.deleteSubtree(t1.getNode("F"), false);
            if (t1.getNumberOfExternalNodes() != 3) {
                return false;
            }
            t1.toNewHampshireX();
            t1.deleteSubtree(t1.getNode("D"), false);
            t1.toNewHampshireX();
            if (t1.getNumberOfExternalNodes() != 3) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("def"), false);
            t1.toNewHampshireX();
            if (t1.getNumberOfExternalNodes() != 2) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("B"), false);
            t1.toNewHampshireX();
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("C"), false);
            t1.toNewHampshireX();
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("abc"), false);
            t1.toNewHampshireX();
            if (t1.getNumberOfExternalNodes() != 1) {
                return false;
            }
            t1.deleteSubtree(t1.getNode("r"), false);
            if (t1.getNumberOfExternalNodes() != 0) {
                return false;
            }
            if (!t1.isEmpty()) {
                return false;
            }
            final Phylogeny t2 = factory.create("(((1,2,3)A,B,C)abc,(D,E,F)def)r", new NHXParser())[0];
            t2.deleteSubtree(t2.getNode("A"), false);
            t2.toNewHampshireX();
            if (t2.getNumberOfExternalNodes() != 5) {
                return false;
            }
            t2.deleteSubtree(t2.getNode("abc"), false);
            t2.toNewHampshireX();
            if (t2.getNumberOfExternalNodes() != 3) {
                return false;
            }
            t2.deleteSubtree(t2.getNode("def"), false);
            t2.toNewHampshireX();
            if (t2.getNumberOfExternalNodes() != 1) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testSupportCount() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0_1 = factory.create("(((A,B),C),(D,E))", new NHXParser())[0];
            final Phylogeny[] phylogenies_1 = factory.create("(((A,B),C),(D,E)) " + "(((C,B),A),(D,E))"
                            + "(((A,B),C),(D,E)) " + "(((A,B),C),(D,E))" + "(((A,B),C),(D,E))" + "(((C,B),A),(D,E))"
                            + "(((E,B),D),(C,A))" + "(((C,B),A),(D,E))" + "(((A,B),C),(D,E))" + "(((A,B),C),(D,E))",
                    new NHXParser());
            SupportCount.count(t0_1, phylogenies_1, true, false);
            final Phylogeny t0_2 = factory.create("(((((A,B),C),D),E),(F,G))", new NHXParser())[0];
            final Phylogeny[] phylogenies_2 = factory.create("(((((A,B),C),D),E),(F,G))"
                            + "(((((A,B),C),D),E),((F,G),X))" + "(((((A,Y),B),C),D),((F,G),E))" + "(((((A,B),C),D),E),(F,G))"
                            + "(((((A,B),C),D),E),(F,G))" + "(((((A,B),C),D),E),(F,G))" + "(((((A,B),C),D),E),(F,G),Z)"
                            + "(((((A,B),C),D),E),(F,G))" + "((((((A,B),C),D),E),F),G)" + "(((((X,Y),F,G),E),((A,B),C)),D)",
                    new NHXParser());
            SupportCount.count(t0_2, phylogenies_2, true, false);
            final PhylogenyNodeIterator it = t0_2.iteratorPostorder();
            while (it.hasNext()) {
                final PhylogenyNode n = it.next();
                if (!n.isExternal() && (PhylogenyMethods.getConfidenceValue(n) != 10)) {
                    return false;
                }
            }
            final Phylogeny t0_3 = factory.create("(((A,B)ab,C)abc,((D,E)de,F)def)", new NHXParser())[0];
            final Phylogeny[] phylogenies_3 = factory.create("(((A,B),C),((D,E),F))" + "(((A,C),B),((D,F),E))"
                    + "(((C,A),B),((F,D),E))" + "(((A,B),F),((D,E),C))" + "(((((A,B),C),D),E),F)", new NHXParser());
            SupportCount.count(t0_3, phylogenies_3, true, false);
            t0_3.reRoot(t0_3.getNode("def").getId());
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("ab")) != 3) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("abc")) != 4) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("def")) != 4) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("de")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("A")) != 5) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("B")) != 5) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("C")) != 5) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("D")) != 5) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("E")) != 5) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_3.getNode("F")) != 5) {
                return false;
            }
            final Phylogeny t0_4 = factory.create("(((((A,B)1,C)2,D)3,E)4,F)", new NHXParser())[0];
            final Phylogeny[] phylogenies_4 = factory
                    .create("((((((A,X),C),B),D),E),F) " + "(((A,B,Z),C,Q),(((D,Y),E),F))", new NHXParser());
            SupportCount.count(t0_4, phylogenies_4, true, false);
            t0_4.reRoot(t0_4.getNode("F").getId());
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("1")) != 1) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("2")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("3")) != 1) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("4")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("A")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("B")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("C")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("D")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("E")) != 2) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(t0_4.getNode("F")) != 2) {
                return false;
            }
            Phylogeny a = factory.create("(((((A,B)1,C)2,D)3,E)4,F)", new NHXParser())[0];
            final Phylogeny b1 = factory.create("(((((B,A)1,C)2,D)3,E)4,F)", new NHXParser())[0];
            double d = SupportCount.compare(b1, a, true, true, true);
            if (!Test.isEqual(d, 5.0 / 5.0)) {
                return false;
            }
            a = factory.create("(((((A,B)1,C)2,D)3,E)4,F)", new NHXParser())[0];
            final Phylogeny b2 = factory.create("(((((C,B)1,A)2,D)3,E)4,F)", new NHXParser())[0];
            d = SupportCount.compare(b2, a, true, true, true);
            if (!Test.isEqual(d, 4.0 / 5.0)) {
                return false;
            }
            a = factory.create("(((((A,B)1,C)2,D)3,E)4,F)", new NHXParser())[0];
            final Phylogeny b3 = factory.create("(((((F,C)1,A)2,B)3,D)4,E)", new NHXParser())[0];
            d = SupportCount.compare(b3, a, true, true, true);
            if (!Test.isEqual(d, 2.0 / 5.0)) {
                return false;
            }
            a = factory.create("(((((A,B)1,C)2,D)3,E)4,F)r", new NHXParser())[0];
            final Phylogeny b4 = factory.create("(((((F,C)1,A)2,B)3,D)4,E)r", new NHXParser())[0];
            d = SupportCount.compare(b4, a, true, true, false);
            if (!Test.isEqual(d, 1.0 / 5.0)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testSupportTransfer() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny p1 = factory.create("(((A,B)ab:97,C)abc:57,((D,E)de:10,(F,G)fg:50,(H,I)hi:64)defghi)",
                    new NHXParser())[0];
            final Phylogeny p2 = factory
                    .create("(((A:0.1,B:0.3)ab:0.4,C)abc:0.5,((D,E)de,(F,G)fg,(H,I)hi:0.59)defghi)",
                            new NHXParser())[0];
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("ab")) >= 0.0) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("abc")) >= 0.0) {
                return false;
            }
            support_transfer.moveBranchLengthsToBootstrap(p1);
            support_transfer.transferSupportValues(p1, p2);
            if (p2.getNode("ab").getDistanceToParent() != 0.4) {
                return false;
            }
            if (p2.getNode("abc").getDistanceToParent() != 0.5) {
                return false;
            }
            if (p2.getNode("hi").getDistanceToParent() != 0.59) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("ab")) != 97) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("abc")) != 57) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("de")) != 10) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("fg")) != 50) {
                return false;
            }
            if (PhylogenyMethods.getConfidenceValue(p2.getNode("hi")) != 64) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testTaxonomyExtraction() {
        try {
            final PhylogenyNode n0 = PhylogenyNode
                    .createInstanceFromNhxString("sd_12345678", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n0.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n1 = PhylogenyNode
                    .createInstanceFromNhxString("sd_12345x", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n1.getNodeData().isHasTaxonomy()) {
                System.out.println(n1.toString());
                return false;
            }
            final PhylogenyNode n2x = PhylogenyNode
                    .createInstanceFromNhxString("12345", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n2x.getNodeData().isHasTaxonomy()) {
                return false;
            }
            final PhylogenyNode n3 = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG_12345", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n3.getNodeData().getTaxonomy().getIdentifier().getValue().equals("12345")) {
                System.out.println(n3.toString());
                return false;
            }
            final PhylogenyNode n4 = PhylogenyNode
                    .createInstanceFromNhxString("blag-12345", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n4.getNodeData().isHasTaxonomy()) {
                System.out.println(n4.toString());
                return false;
            }
            final PhylogenyNode n5 = PhylogenyNode
                    .createInstanceFromNhxString("12345-blag", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n5.getNodeData().isHasTaxonomy()) {
                System.out.println(n5.toString());
                return false;
            }
            final PhylogenyNode n6 = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG-12345-blag",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n6.getNodeData().isHasTaxonomy()) {
                System.out.println(n6.toString());
                return false;
            }
            final PhylogenyNode n7 = PhylogenyNode
                    .createInstanceFromNhxString("BL-12345_blag", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n7.getNodeData().isHasTaxonomy()) {
                System.out.println(n7.toString());
                return false;
            }
            final PhylogenyNode n8 = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG_12345-blag",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n8.getNodeData().getTaxonomy().getIdentifier().getValue().equals("12345")) {
                System.out.println(n8.toString());
                return false;
            }
            final PhylogenyNode n9 = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG_12345/blag",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n9.getNodeData().getTaxonomy().getIdentifier().getValue().equals("12345")) {
                System.out.println(n9.toString());
                return false;
            }
            final PhylogenyNode n10x = PhylogenyNode
                    .createInstanceFromNhxString("BLAG!_12X45-blag",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n10x.getNodeData().isHasTaxonomy()) {
                System.out.println(n10x.toString());
                return false;
            }
            final PhylogenyNode n10xx = PhylogenyNode
                    .createInstanceFromNhxString("BLAG!_1YX45-blag",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (n10xx.getNodeData().isHasTaxonomy()) {
                System.out.println(n10xx.toString());
                return false;
            }
            final PhylogenyNode n10 = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG_9YX45-blag",
                            NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n10.getNodeData().getTaxonomy().getTaxonomyCode().equals("9YX45")) {
                System.out.println(n10.toString());
                return false;
            }
            final PhylogenyNode n10v = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG_BPM1-blag", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n10v.getNodeData().getTaxonomy().getTaxonomyCode().equals("BPM1")) {
                System.out.println(n10v.toString());
                return false;
            }
            final PhylogenyNode n10v2 = PhylogenyNode
                    .createInstanceFromNhxString("BLAGG_ABV-blag", NHXParser.TAXONOMY_EXTRACTION.PFAM_STYLE_RELAXED);
            if (!n10v2.getNodeData().getTaxonomy().getTaxonomyCode().equals("ABV")) {
                System.out.println(n10v2.toString());
                return false;
            }
            final PhylogenyNode n11 = PhylogenyNode
                    .createInstanceFromNhxString("BLAG@_Mus_musculus", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n11.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus")) {
                System.out.println(n11.toString());
                return false;
            }
            final PhylogenyNode n12 = PhylogenyNode
                    .createInstanceFromNhxString("BLA_G_Mus_musculus_musculus",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n12.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus musculus")) {
                System.out.println(n12.toString());
                return false;
            }
            final PhylogenyNode n13 = PhylogenyNode
                    .createInstanceFromNhxString("BLAaG_Mus_musculus1", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (n13.getNodeData().isHasTaxonomy()) {
                System.out.println(n13.toString());
                return false;
            }
            final PhylogenyNode n14 = PhylogenyNode
                    .createInstanceFromNhxString("Mus_musculus_392", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n14.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus")) {
                System.out.println(n14.toString());
                return false;
            }
            final PhylogenyNode n15 = PhylogenyNode
                    .createInstanceFromNhxString("Mus_musculus_K392", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n15.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus")) {
                System.out.println(n15.toString());
                return false;
            }
            final PhylogenyNode n16 = PhylogenyNode
                    .createInstanceFromNhxString("Mus musculus 392", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n16.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus")) {
                System.out.println(n16.toString());
                return false;
            }
            final PhylogenyNode n17 = PhylogenyNode
                    .createInstanceFromNhxString("Mus musculus K392", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n17.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus")) {
                System.out.println(n17.toString());
                return false;
            }
            final PhylogenyNode n18 = PhylogenyNode
                    .createInstanceFromNhxString("Mus_musculus_musculus_392",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n18.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus musculus")) {
                System.out.println(n18.toString());
                return false;
            }
            final PhylogenyNode n19 = PhylogenyNode
                    .createInstanceFromNhxString("Mus_musculus_musculus_K392",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n19.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus musculus")) {
                System.out.println(n19.toString());
                return false;
            }
            final PhylogenyNode n20 = PhylogenyNode
                    .createInstanceFromNhxString("Mus musculus musculus 392",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n20.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus musculus")) {
                System.out.println(n20.toString());
                return false;
            }
            final PhylogenyNode n21 = PhylogenyNode
                    .createInstanceFromNhxString("Mus musculus musculus K392",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n21.getNodeData().getTaxonomy().getScientificName().equals("Mus musculus musculus")) {
                System.out.println(n21.toString());
                return false;
            }
            final PhylogenyNode n23 = PhylogenyNode
                    .createInstanceFromNhxString("9EMVE_Nematostella_vectensis",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n23.getNodeData().getTaxonomy().getScientificName().equals("Nematostella vectensis")) {
                System.out.println(n23.toString());
                return false;
            }
            final PhylogenyNode n24 = PhylogenyNode
                    .createInstanceFromNhxString("9EMVE_Nematostella", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n24.getNodeData().getTaxonomy().getTaxonomyCode().equals("9EMVE")) {
                System.out.println(n24.toString());
                return false;
            }
            //
            final PhylogenyNode n25 = PhylogenyNode
                    .createInstanceFromNhxString("Nematostella_vectensis_NEMVE",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n25.getNodeData().getTaxonomy().getTaxonomyCode().equals("NEMVE")) {
                System.out.println(n25.toString());
                return false;
            }
            final PhylogenyNode n26 = PhylogenyNode
                    .createInstanceFromNhxString("Nematostella_vectensis_9EMVE",
                            NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n26.getNodeData().getTaxonomy().getScientificName().equals("Nematostella vectensis")) {
                System.out.println(n26.toString());
                return false;
            }
            final PhylogenyNode n27 = PhylogenyNode
                    .createInstanceFromNhxString("Nematostella_9EMVE", NHXParser.TAXONOMY_EXTRACTION.AGGRESSIVE);
            if (!n27.getNodeData().getTaxonomy().getTaxonomyCode().equals("9EMVE")) {
                System.out.println(n27.toString());
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testTreeCopy() {
        try {
            final String str_0 = "((((a,b),c),d)[&&NHX:S=lizards],e[&&NHX:S=reptiles])r[&&NHX:S=animals]";
            final Phylogeny t0 = Phylogeny.createInstanceFromNhxString(str_0);
            final Phylogeny t1 = t0.copy();
            if (!t1.toNewHampshireX().equals(t0.toNewHampshireX())) {
                return false;
            }
            if (!t1.toNewHampshireX().equals(str_0)) {
                return false;
            }
            t0.deleteSubtree(t0.getNode("c"), true);
            t0.deleteSubtree(t0.getNode("a"), true);
            t0.getRoot().getNodeData().getTaxonomy().setScientificName("metazoa");
            t0.getNode("b").setName("Bee");
            if (!t0.toNewHampshireX().equals("((Bee,d)[&&NHX:S=lizards],e[&&NHX:S=reptiles])r[&&NHX:S=metazoa]")) {
                return false;
            }
            if (!t1.toNewHampshireX().equals(str_0)) {
                return false;
            }
            t0.deleteSubtree(t0.getNode("e"), true);
            t0.deleteSubtree(t0.getNode("Bee"), true);
            t0.deleteSubtree(t0.getNode("d"), true);
            if (!t1.toNewHampshireX().equals(str_0)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace();
            return false;
        }
        return true;
    }

    private static boolean testTreeMethods() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((((A,B)ab,C)abc,D)abcd,E)", new NHXParser())[0];
            PhylogenyMethods.collapseSubtreeStructure(t0.getNode("abcd"));
            if (!t0.toNewHampshireX().equals("((A,B,C,D)abcd,E)")) {
                System.out.println(t0.toNewHampshireX());
                return false;
            }
            final Phylogeny t1 = factory.create("((((A:0.1,B)ab:0.2,C)abc:0.3,D)abcd:0.4,E)", new NHXParser())[0];
            PhylogenyMethods.collapseSubtreeStructure(t1.getNode("abcd"));
            if (!isEqual(t1.getNode("A").getDistanceToParent(), 0.6)) {
                return false;
            }
            if (!isEqual(t1.getNode("B").getDistanceToParent(), 0.5)) {
                return false;
            }
            if (!isEqual(t1.getNode("C").getDistanceToParent(), 0.3)) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

    private static boolean testPhylogenyMethods() {
        try {
            final PhylogenyFactory factory = ParserBasedPhylogenyFactory.getInstance();
            final Phylogeny t0 = factory.create("((((A,B)ab,C)abc,D)abcd,E)r", new NHXParser())[0];
            if (PhylogenyMethods.calculateLevel(t0.getNode("A")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("B")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("ab")) != 1) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("C")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("abc")) != 2) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("D")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("abcd")) != 3) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("E")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t0.getNode("r")) != 4) {
                return false;
            }
            final Phylogeny t1 = factory.create("((((A,B)ab,C)abc,D)abcd,E,((((((X)1)2)3)4)5)6)r",
                    new NHXParser())[0];
            if (PhylogenyMethods.calculateLevel(t1.getNode("r")) != 7) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("X")) != 0) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("6")) != 6) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("5")) != 5) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("4")) != 4) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("3")) != 3) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("2")) != 2) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("1")) != 1) {
                return false;
            }
            if (PhylogenyMethods.calculateLevel(t1.getNode("abcd")) != 3) {
                return false;
            }
        } catch (final Exception e) {
            e.printStackTrace(System.out);
            return false;
        }
        return true;
    }

}
