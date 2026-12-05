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

import java.awt.Color;
import java.awt.Dimension;

import org.forester.archaeopteryx.Options.CLADOGRAM_TYPE;
import org.forester.util.ForesterConstants;

public final class AptxConstants {

    public final static String PRG_NAME = "Archaeopteryx";
    final static String VERSION = "0.11.210";
    final static String PRG_DATE = "2026-12-04";
    // The first three are bundled and registered at startup (see FontResources), so they are always
    // present and give identical, reproducible figure type across platforms; the rest are fallbacks.
    final static String[] DEFAULT_FONT_CHOICES = {
            "Source Sans 3", "Liberation Sans", "Noto Sans", "Arial Unicode MS", "Dialog", "SansSerif", "Sans",
            "Arial", "Helvetica"};
    // Default tree (large/tip-label) font size; small font is this minus 2. Tuned up from 10 for a more
    // readable, publication-ready look out of the box (Source Sans 3 reads well here).
    final static int DEFAULT_TREE_FONT_SIZE = 12;
    final static int DOMAIN_STRUCTURE_DEFAULT_WIDTH = 100;
    final static String AUTHOR_EMAIL = "czmasek AT jcvi DOT org";
    final static int DOMAIN_STRUCTURE_E_VALUE_THR_DEFAULT_EXP = -3;
    final static float BUTTON_ZOOM_IN_FACTOR = 1.25f;
    final static float BUTTON_ZOOM_OUT_FACTOR = 1 / AptxConstants.BUTTON_ZOOM_IN_FACTOR;
    final static float BUTTON_ZOOM_IN_X_CORRECTION_FACTOR = 1.2f;
    final static float BUTTON_ZOOM_OUT_X_CORRECTION_FACTOR = 1 / AptxConstants.BUTTON_ZOOM_IN_X_CORRECTION_FACTOR;
    final static float WHEEL_ZOOM_IN_FACTOR = 1.08f;
    final static float WHEEL_ZOOM_OUT_FACTOR = 1 / AptxConstants.WHEEL_ZOOM_IN_FACTOR;
    final static float WHEEL_ZOOM_IN_X_CORRECTION_FACTOR = 1.085f;
    final static float WHEEL_ZOOM_OUT_X_CORRECTION_FACTOR = 1 / AptxConstants.WHEEL_ZOOM_IN_X_CORRECTION_FACTOR;
    static final double EXT_NODE_INFO_LENGTH_MAX_RATIO = 0.95;
    static final int MAX_TREES_TO_LOAD = 100;
    final static float PDF_LINE_WIDTH_DEFAULT = 0.5f;
    // The Archaeopteryx website. "Archaeopteryx Home" and "Documentation" both point here (there is no separate
    // documentation site yet); APTX_GITHUB is the source repository. The JS version points at its own SITE, where
    // the viewer actually runs in the browser -- not at its source repository, which is what a reader following a
    // "run it online" menu item is least likely to want.
    final static String APTX_WEB_SITE = "https://cmzmasek.github.io/archaeopteryx/";
    final static String APTX_JS_WEB_SITE = "https://cmzmasek.github.io/archaeopteryx-js/";
    final static String APTX_DOC_SITE = "https://cmzmasek.github.io/archaeopteryx/";
    final static String APTX_GITHUB = "https://github.com/cmzmasek/forester";
    final static String PHYLOXML_REFERENCE_URL = "https://www.biomedcentral.com/1471-2105/10/356/";
    final static String PHYLOXML_REFERENCE_SHORT = "Han MV and Zmasek CM (2009), BMC Bioinformatics, 10:356";
    final static short NUMBER_OF_DIGITS_AFTER_COMMA_FOR_BRANCH_LENGTH_VALUES_DEFAULT = 3;
    final static short NUMBER_OF_DIGITS_AFTER_COMMA_FOR_CONFIDENCE_VALUES_DEFAULT = 2;
    public static final boolean NH_PARSING_IGNORE_QUOTES_DEFAULT = false;
    static final CLADOGRAM_TYPE CLADOGRAM_TYPE_DEFAULT = CLADOGRAM_TYPE.LINED_UP;
    final static String BACKUP_FILE_SUFFIX = ".BAK";
    final static double MIN_NOT_COLLAPSE_DEFAULT = 50;
    public final static Color DOMAIN_BASE_COLOR_FOR_PDF = new Color(100,
            100,
            100);
    final static short DEFAULT_NODE_SHAPE_SIZE_DEFAULT = 5;
    final static int   TIP_IMAGE_SIZE_DEFAULT           = 40; // tip-image target height (px); user-adjustable
    // How the width of a rectangular tree view is divided between the tree and everything drawn beside it
    // (LayoutWidthBudget). The tree is allocated its share FIRST and is never merely the remainder -- before this
    // existed, labels + domains + alignment + legend could each cap themselves against the FULL width, sum past
    // 100%, and leave the tree a negative width, i.e. a single line.
    final static double TREE_WIDTH_SHARE_DEFAULT        = 0.40; // the tree's guaranteed share out of the box
    final static double TREE_WIDTH_SHARE_MIN            = 0.25; // ...and the least the slider will let it drop to
    final static double TREE_WIDTH_SHARE_MAX            = 0.80;
    // The smallest the tip-label auto-fit may shrink the font to while fitting the labels into the width the
    // budget leaves them. Below this a label is not smaller, it is unreadable -- so the labels overflow instead
    // and the budget absorbs it (LayoutWidthBudget). Named here so a test can pin the shipped value.
    final static int   LABEL_AUTOFIT_MIN_FONT_SIZE      = 6;
    final static int   MSA_COLUMN_WIDTH_DEFAULT         = 7;  // alignment cell width (px/residue); user-adjustable
    final static int   MSA_COLUMN_WIDTH_MIN             = 1;
    final static int   MSA_COLUMN_WIDTH_MAX             = 40;
    final static int   MSA_CONSERVATION_BAR_HEIGHT_MIN  = 22; // the conservation bar area, at least this tall (px)
    final static int   MSA_CONSERVATION_TOP_GAP          = 4;  // separates the conservation band from the last row
    // A sequence logo's band, at least this tall (px). A stack of letters needs room a bar does not: at the
    // bar's 22 px a three-residue column gives ~7 px a letter, which is a smudge. Joint with archaeopteryx.js.
    final static int   MSA_LOGO_BAND_HEIGHT_MIN         = 46;
    // A logo letter is MEASURED at this size and then scaled to its own height, so the scale factors stay
    // well-conditioned; it is never the size anything is drawn at.
    final static int   MSA_LOGO_GLYPH_MEASURE_SIZE      = 24;
    // Below half a pixel of ink a letter is a smear that still costs a glyph to render, so it is skipped.
    final static double MSA_LOGO_MIN_LETTER_PX          = 0.5;
    // "Export at a fixed size" (ExportSizeSpec): DPI + width/height bounds and the default journal-figure size.
    final static int    EXPORT_SIZE_DPI_DEFAULT         = 300; // publication default
    final static int    EXPORT_SIZE_DPI_MIN             = 72;
    final static int    EXPORT_SIZE_DPI_MAX             = 1200;
    final static double EXPORT_SIZE_DIM_MIN             = 0.1;    // min width/height, in the selected unit
    final static double EXPORT_SIZE_DIM_MAX             = 20000;  // max width/height, in the selected unit
    final static double EXPORT_SIZE_WIDTH_MM_DEFAULT    = 170;    // double-column journal figure width (mm)
    final static double EXPORT_SIZE_HEIGHT_MM_DEFAULT   = 120;
    // External node names longer than this (e.g. whole UniProt/NCBI FASTA-header descriptions pasted in
    // as labels) are shown head + "…" when "Shorten Labels" is on. Also the threshold at which that
    // Diameters (px) of the internal-node support symbols drawn on the middle of a branch: in SIZE_SCALED mode
    // the smallest dot (low support) and the largest (full support) -- the diameter IS the value, so these are the
    // scale's ends. A SUPPORT DOT (THRESHOLD_MARKS) is one yes/no dot at or above the cutoff, at the size the user
    // sets (Settings > Fonts, Nodes and Branches > "Support dot size"; Christian, 2026-11-05), by default the default
    // node size (was the 8 px of full support until 0.11.184; Christian, 2026-10-16: "too large"). The range is the
    // spinner's and the saved preference's clamp.
    public final static float SUPPORT_SYMBOL_MIN_DIAMETER = 2.0f;
    public final static float SUPPORT_SYMBOL_MAX_DIAMETER = 8.0f;
    /** An ancestral-state pie's diameter (px), per tab: 0 = automatic (2.5 x the node size, at least 10 px). */
    public final static int   ANCESTRAL_PIE_SIZE_AUTOMATIC = 0;
    public final static int   ANCESTRAL_PIE_SIZE_MAX       = 40;
    public final static int   SUPPORT_DOT_SIZE_DEFAULT    = 5;
    public final static int   SUPPORT_DOT_SIZE_MIN        = 1;
    public final static int   SUPPORT_DOT_SIZE_MAX        = 30;
}
