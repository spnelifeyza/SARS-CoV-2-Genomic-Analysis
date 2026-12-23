"""Main entry point for the GenomeLab dashboard."""

from pathlib import Path
import sys

import streamlit as st


# ============================================================
# PROJECT PATH
# ============================================================

PROJECT_ROOT = Path(__file__).resolve().parents[1]

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


# ============================================================
# DASHBOARD IMPORTS
# ============================================================

from dashboard.theme import apply_theme

from dashboard.views.overview import render_overview
from dashboard.views.dataset import render_dataset
from dashboard.views.preprocessing import render_preprocessing
from dashboard.views.alignment import render_alignment
from dashboard.views.mutation import render_mutation
from dashboard.views.phylogenetic import render_phylogenetic
from dashboard.views.variant_comparison import render_variant_comparison
from dashboard.views.exports import render_exports
from dashboard.views.pipeline import render_pipeline


# ============================================================
# PAGE CONFIGURATION
# ============================================================

st.set_page_config(
    page_title="GenomeLab | SARS-CoV-2 Genomic Analysis",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

apply_theme()


# ============================================================
# PAGE DEFINITIONS
# ============================================================

PAGES = {
    "Overview": {
        "icon": ":material/dashboard:",
        "path": "overview",
        "description": (
            "Project overview and key genomic statistics."
        ),
    },

    "Dataset Explorer": {
        "icon": ":material/database:",
        "path": "dataset-explorer",
        "description": (
            "Explore genome sequences and metadata."
        ),
    },

    "Preprocessing": {
        "icon": ":material/filter_alt:",
        "path": "preprocessing",
        "description": (
            "Data cleaning, standardization and validation."
        ),
    },

    "Sequence Alignment": {
        "icon": ":material/align_horizontal_left:",
        "path": "sequence-alignment",
        "description": (
            "Multiple, global and local sequence alignment."
        ),
    },

    "Mutation Analysis": {
        "icon": ":material/genetics:",
        "path": "mutation-analysis",
        "description": (
            "Nucleotide and amino acid mutation analysis."
        ),
    },

    "Phylogenetic Analysis": {
        "icon": ":material/account_tree:",
        "path": "phylogenetic-analysis",
        "description": (
            "Evolutionary relationships and genetic distances."
        ),
    },

    "Variant Comparison": {
        "icon": ":material/compare_arrows:",
        "path": "variant-comparison",
        "description": (
            "Comparative analysis of SARS-CoV-2 variants."
        ),
    },

    "Reports & Export": {
        "icon": ":material/download:",
        "path": "reports-and-export",
        "description": (
            "Access and download generated analysis results."
        ),
    },

    "Pipeline & Tests": {
        "icon": ":material/settings:",
        "path": "pipeline-and-tests",
        "description": (
            "Analysis workflows and software validation."
        ),
    },
}


# ============================================================
# NAVIGATION GROUPS
# ============================================================

PAGE_GROUPS = {
    "Workspace": [
        "Overview",
        "Dataset Explorer",
    ],

    "Genomic Analysis": [
        "Preprocessing",
        "Sequence Alignment",
        "Mutation Analysis",
        "Phylogenetic Analysis",
        "Variant Comparison",
    ],

    "Project Management": [
        "Reports & Export",
        "Pipeline & Tests",
    ],
}


# ============================================================
# SIDEBAR BRAND
# ============================================================

SIDEBAR_BRAND = """
<div class="sidebar-brand">

    <div class="sidebar-brand-icon">
        <span class="brand-dna">genetics</span>
    </div>

    <div>
        <div class="sidebar-brand-title">
            GenomeLab
        </div>

        <div class="sidebar-brand-subtitle">
            SARS-CoV-2 ANALYTICS
        </div>
    </div>

</div>
"""


# ============================================================
# SIDEBAR FOOTER
# ============================================================

SIDEBAR_FOOTER = """
<div class="sidebar-footer">

    <div class="sidebar-footer-title">
        Gazi University
    </div>

    <div>Computer Engineering</div>

    <div>Bioinformatics Course Project</div>

    <div class="sidebar-team-names">
        Feyza SAPAN - Yiğit ÜNAL
    </div>

</div>
"""


# ============================================================
# PAGE HEADER
# ============================================================

def render_page_header(
    title: str,
    description: str,
) -> None:
    """Render the shared page header."""

    st.html(
        f"""
        <div class="page-header">
            <h1>{title}</h1>
            <p>{description}</p>
        </div>
        """
    )


# ============================================================
# PAGE CONTENT ROUTER
# ============================================================

def render_page(page_name: str) -> None:
    """Render the selected dashboard page."""

    # --------------------------------------------------------
    # GENOMIC ANALYSIS PAGES
    # --------------------------------------------------------

    if page_name == "Preprocessing":
        render_preprocessing()
        return

    if page_name == "Sequence Alignment":
        render_alignment()
        return

    if page_name == "Mutation Analysis":
        render_mutation()
        return

    if page_name == "Phylogenetic Analysis":
        render_phylogenetic()
        return

    if page_name == "Variant Comparison":
        render_variant_comparison()
        return

    # --------------------------------------------------------
    # PROJECT MANAGEMENT PAGES
    # --------------------------------------------------------

    if page_name == "Reports & Export":
        render_exports()
        return

    if page_name == "Pipeline & Tests":
        render_pipeline()
        return

    # --------------------------------------------------------
    # SHARED PAGE HEADER
    # --------------------------------------------------------

    page = PAGES[page_name]

    render_page_header(
        page_name,
        page["description"],
    )

    # --------------------------------------------------------
    # WORKSPACE PAGES
    # --------------------------------------------------------

    if page_name == "Overview":
        render_overview()
        return

    if page_name == "Dataset Explorer":
        render_dataset()
        return


# ============================================================
# PAGE FACTORY
# ============================================================

def create_page(page_name: str):
    """Create a callable dashboard page."""

    def page():
        render_page(page_name)

    return page


# ============================================================
# REGISTER DASHBOARD PAGES
# ============================================================

page_objects = {}

for page_name, page_config in PAGES.items():

    page_objects[page_name] = st.Page(
        create_page(page_name),

        title=page_name,

        icon=page_config["icon"],

        url_path=page_config["path"],

        default=(page_name == "Overview"),
    )


# ============================================================
# NAVIGATION
# ============================================================

navigation = st.navigation(
    list(page_objects.values()),

    position="hidden",
)


# ============================================================
# ACTIVE PAGE DETECTION
# ============================================================

def is_active_page(page_name: str) -> bool:
    """Return whether the given page is currently selected."""

    return (
        navigation.url_path
        == page_objects[page_name].url_path
    )


# ============================================================
# NAVIGATION BUTTON
# ============================================================

def render_navigation_button(page_name: str) -> None:
    """Render a navigation button with its active state."""

    active = is_active_page(page_name)

    button_type = (
        "primary"
        if active
        else "secondary"
    )

    clicked = st.button(
        label=page_name,

        icon=PAGES[page_name]["icon"],

        key=f"nav_{PAGES[page_name]['path']}",

        type=button_type,

        width="stretch",
    )

    if clicked and not active:

        st.switch_page(
            page_objects[page_name]
        )


# ============================================================
# SIDEBAR RENDERER
# ============================================================

def render_sidebar() -> None:
    """Render the GenomeLab sidebar."""

    with st.sidebar:

        # ----------------------------------------------------
        # PROJECT BRAND
        # ----------------------------------------------------

        st.html(SIDEBAR_BRAND)

        st.html(
            '<div class="sidebar-divider"></div>'
        )

        # ----------------------------------------------------
        # NAVIGATION GROUPS
        # ----------------------------------------------------

        for group_name, page_names in PAGE_GROUPS.items():

            st.html(
                f"""
                <div class="sidebar-section">
                    {group_name}
                </div>
                """
            )

            for page_name in page_names:

                render_navigation_button(
                    page_name
                )

        # ----------------------------------------------------
        # PROJECT INFORMATION
        # ----------------------------------------------------

        st.html(
            '<div class="sidebar-divider"></div>'
        )

        st.html(SIDEBAR_FOOTER)


# ============================================================
# RUN APPLICATION
# ============================================================

render_sidebar()

navigation.run()