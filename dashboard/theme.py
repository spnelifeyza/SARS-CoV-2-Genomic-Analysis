"""Shared visual theme for the GenomeLab dashboard."""

import streamlit as st


# ============================================================
# TYPOGRAPHY
# ============================================================

FONT_FAMILY = "Poppins, sans-serif"


# ============================================================
# COLOR PALETTE
# ============================================================

COLORS = {
    "primary": "#96849F",
    "secondary": "#B9A8C3",
    "accent": "#D8AEC2",

    "dark": "#493E50",
    "background": "#F4F1F3",
    "surface": "#FAF7F8",

    "lavender": "#E8DFEA",
    "pink": "#EEDFE5",
    "border": "#DDD5E0",

    "text": "#493E50",
    "heading": "#55465E",
    "muted": "#75697C",

    "sidebar": "#706478",
    "sidebar_end": "#786B80",
    "sidebar_text": "#FFFFFF",
    "sidebar_muted": "#F1EAF3",
    "sidebar_hover": "#897B91",
    "sidebar_active": "#E4DAE8",
    "sidebar_active_text": "#493E50",
    "sidebar_border": "#95879E",

    "grid": "#E6DFE8",

    "success": "#47866A",
    "warning": "#B88636",
    "error": "#C45B78",
}


# ============================================================
# VARIANT COLORS
# ============================================================

VARIANT_COLORS = {
    "Reference": "#9CA3AF",
    "Alpha": "#D89AB5",
    "Beta": "#91ADC8",
    "Gamma": "#92B5A4",
    "Delta": "#DFB28D",
    "Omicron": "#AC95C8",
}


# ============================================================
# MUTATION COLORS
# ============================================================

MUTATION_COLORS = {
    "substitution": "#AC95C8",
    "insertion": "#D89AB5",
    "deletion": "#DFB28D",
}


# ============================================================
# CHART COLORS
# ============================================================

CHART_COLORS = [
    "#AC95C8",
    "#D89AB5",
    "#91ADC8",
    "#92B5A4",
    "#DFB28D",
    "#9CA3AF",
]


# ============================================================
# GLOBAL CSS
# ============================================================

GLOBAL_CSS = f"""
<style>

@import url(
    'https://fonts.googleapis.com/css2?family=Poppins:wght@300;400;500;600;700&display=swap'
);

@import url(
    'https://fonts.googleapis.com/css2?family=Material+Symbols+Rounded&display=swap'
);


/* ==========================================================
   GLOBAL TYPOGRAPHY
   ========================================================== */

html,
body,
.stApp,
button,
input,
textarea,
select,
[data-testid="stMarkdownContainer"] {{
    font-family: {FONT_FAMILY} !important;
}}

h1, h2, h3, h4, h5, h6 {{
    font-family: {FONT_FAMILY} !important;
    color: {COLORS["heading"]};
    font-weight: 600;
    letter-spacing: -0.5px;
}}


/* ==========================================================
   MAIN APPLICATION
   ========================================================== */

.stApp {{
    background-color: {COLORS["background"]};
    color: {COLORS["text"]};
}}

[data-testid="stHeader"] {{
    display: flex !important;
    visibility: visible !important;
    background: transparent !important;
    pointer-events: none !important;
    z-index: 999 !important;
}}

[data-testid="stHeader"] button,
[data-testid="stHeader"] a,
[data-testid="stHeader"] [role="button"] {{
    pointer-events: auto !important;
}}

[data-testid="stDecoration"],
[data-testid="stDeployButton"],
[data-testid="stStatusWidget"],
#MainMenu,
footer {{
    display: none !important;
}}


/* ==========================================================
   SIDEBAR REOPENING CONTROL
   ========================================================== */

[data-testid="stSidebarCollapsedControl"],
[data-testid="stExpandSidebarButton"],
[data-testid="collapsedControl"] {{
    display: flex !important;
    visibility: visible !important;
    opacity: 1 !important;
    pointer-events: auto !important;
    z-index: 1001 !important;
}}

[data-testid="stSidebarCollapsedControl"] button,
[data-testid="collapsedControl"] button {{
    background-color: {COLORS["lavender"]} !important;
    color: {COLORS["heading"]} !important;
    border-radius: 8px !important;
}}

[data-testid="stSidebarCollapsedControl"],
[data-testid="stExpandSidebarButton"],
[data-testid="collapsedControl"] {{
    position: fixed !important;

    top: 16px !important;
    left: 12px !important;

    width: 36px !important;
    height: 36px !important;

    align-items: center !important;
    justify-content: center !important;

    background-color: {COLORS["lavender"]} !important;
    border: 1px solid {COLORS["border"]};
    border-radius: 8px;

    z-index: 1001 !important;
}}


/* ==========================================================
   MAIN CONTENT WHEN SIDEBAR IS CLOSED
   ========================================================== */

.stApp:has(
    [data-testid="stSidebarCollapsedControl"],
    [data-testid="stExpandSidebarButton"],
    [data-testid="collapsedControl"]
)
.block-container {{
    padding-left: 68px !important;
}}


/* ==========================================================
   MAIN CONTENT SPACING
   ========================================================== */

[data-testid="stMainBlockContainer"],
.block-container {{
    max-width: 1600px !important;

    padding-top: 16px !important;
    padding-bottom: 24px !important;

    padding-left: 28px !important;
    padding-right: 28px !important;
}}


/* ==========================================================
   SIDEBAR BASE
   ========================================================== */

[data-testid="stSidebar"] {{
    background: linear-gradient(
        180deg,
        {COLORS["sidebar"]} 0%,
        {COLORS["sidebar_end"]} 100%
    );

    border-right: 1px solid {COLORS["sidebar_border"]};
    font-family: {FONT_FAMILY};
}}

[data-testid="stSidebarContent"] {{
    background: transparent !important;
    padding-top: 0 !important;
    position: relative !important;
}}


/* ==========================================================
   SIDEBAR HEADER
   ========================================================== */

[data-testid="stSidebarHeader"] {{
    display: flex !important;

    position: absolute !important;

    top: 16px !important;
    right: 10px !important;

    width: 28px !important;
    height: 36px !important;
    min-height: 0 !important;

    margin: 0 !important;
    padding: 0 !important;

    align-items: center !important;
    justify-content: center !important;

    background: transparent !important;

    z-index: 1000 !important;
}}


/* ==========================================================
   SIDEBAR COLLAPSE BUTTON
   ========================================================== */

[data-testid="stSidebarCollapseButton"] {{
    display: flex !important;

    width: 28px !important;
    height: 32px !important;

    align-items: center !important;
    justify-content: center !important;

    margin: 0 !important;
    padding: 0 !important;
}}

[data-testid="stSidebarCollapseButton"] button {{
    width: 28px !important;
    height: 32px !important;
    min-height: 0 !important;

    margin: 0 !important;
    padding: 0 !important;

    background: transparent !important;

    border: none !important;
    border-radius: 7px !important;

    color: {COLORS["sidebar_text"]} !important;

    box-shadow: none !important;
}}

[data-testid="stSidebarCollapseButton"] svg,
[data-testid="stSidebarCollapseButton"] span {{
    color: {COLORS["sidebar_text"]} !important;
}}

[data-testid="stSidebarCollapseButton"] button:hover {{
    background-color: {COLORS["sidebar_hover"]} !important;
}}


/* ==========================================================
   SIDEBAR CONTENT SPACING
   ========================================================== */

[data-testid="stSidebarUserContent"] {{
    padding-top: 12px !important;
    padding-bottom: 12px !important;

    padding-left: 16px !important;
    padding-right: 16px !important;
}}

[data-testid="stSidebar"]
[data-testid="stVerticalBlock"] {{
    gap: 6px !important;
}}


/* ==========================================================
   SIDEBAR BRAND
   ========================================================== */

.sidebar-brand {{
    display: flex;

    align-items: center;
    justify-content: flex-start;

    gap: 10px;

    margin: 0;
    padding: 4px 32px 8px 2px;

    text-align: left;
}}

.sidebar-brand-icon {{
    display: flex;

    align-items: center;
    justify-content: center;

    width: 40px;
    height: 40px;
    min-width: 40px;

    border-radius: 10px;

    background-color: rgba(255, 255, 255, 0.12);
    border: 1px solid rgba(255, 255, 255, 0.20);
}}

.brand-dna {{
    font-family: "Material Symbols Rounded" !important;

    font-size: 28px;
    font-weight: 400;
    font-style: normal;

    line-height: 1;
    letter-spacing: normal;

    text-transform: none;
    white-space: nowrap;

    direction: ltr;
    font-feature-settings: "liga";

    color: {COLORS["sidebar_text"]} !important;
}}

.sidebar-brand-title {{
    font-family: {FONT_FAMILY};

    font-size: 22px;
    font-weight: 600;
    line-height: 1.2;
    letter-spacing: -0.8px;

    color: {COLORS["sidebar_text"]};
}}

.sidebar-brand-subtitle {{
    font-family: {FONT_FAMILY};

    font-size: 9px;
    font-weight: 400;
    letter-spacing: 0.5px;

    margin-top: 4px;

    color: {COLORS["sidebar_muted"]};
}}


/* ==========================================================
   SIDEBAR SECTION LABELS
   ========================================================== */

.sidebar-section {{
    font-family: {FONT_FAMILY};

    font-size: 10px;
    font-weight: 600;

    letter-spacing: 1.1px;
    text-transform: uppercase;
    text-align: left;

    color: {COLORS["sidebar_muted"]};

    margin-top: 8px;
    margin-bottom: 0;

    padding-left: 10px;
}}


/* ==========================================================
   SIDEBAR NAVIGATION BUTTONS
   ========================================================== */

[data-testid="stSidebar"] .stButton {{
    width: 100%;

    margin: 0 !important;
    padding: 0 !important;

    text-align: left !important;
}}

[data-testid="stSidebar"] .stButton > button {{
    display: flex !important;

    align-items: center !important;
    justify-content: flex-start !important;

    width: 100% !important;

    height: 38px !important;
    min-height: 38px !important;
    max-height: 38px !important;

    padding: 6px 14px !important;
    margin: 0 !important;

    box-sizing: border-box !important;

    border: 1px solid transparent !important;
    border-radius: 8px !important;

    background-color: transparent !important;
    color: {COLORS["sidebar_text"]} !important;

    font-family: {FONT_FAMILY};
    font-size: 13px !important;
    font-weight: 500 !important;

    text-align: left !important;

    box-shadow: none !important;
    overflow: hidden;

    transition: background-color 0.15s ease;
}}


/* ==========================================================
   NAVIGATION CONTENT ALIGNMENT
   ========================================================== */

[data-testid="stSidebar"] .stButton > button > div {{
    display: flex !important;

    flex: 1 1 auto !important;
    flex-direction: row !important;

    align-items: center !important;
    justify-content: flex-start !important;

    width: 100% !important;

    gap: 8px !important;
    margin: 0 !important;

    text-align: left !important;
}}

[data-testid="stSidebar"] .stButton > button
[data-testid="stButtonContent"] {{
    display: flex !important;

    align-items: center !important;
    justify-content: flex-start !important;

    width: 100% !important;
    text-align: left !important;
}}

[data-testid="stSidebar"] .stButton > button
[data-testid="stMarkdownContainer"] {{
    flex: 1 1 auto !important;

    width: auto !important;

    margin: 0 !important;
    padding: 0 !important;

    text-align: left !important;
}}

[data-testid="stSidebar"] .stButton > button p {{
    color: {COLORS["sidebar_text"]} !important;

    font-size: 13px !important;
    font-weight: 500 !important;

    margin: 0 !important;
    padding: 0 !important;

    line-height: 1.3 !important;

    text-align: left !important;
    white-space: nowrap;
}}

[data-testid="stSidebar"] .stButton > button svg {{
    color: inherit !important;

    flex-shrink: 0 !important;

    width: 18px !important;
    height: 18px !important;
}}

[data-testid="stSidebar"] .stButton > button
[data-testid="stIconMaterial"] {{
    font-family: "Material Symbols Rounded" !important;

    font-size: 18px !important;

    flex-shrink: 0 !important;

    margin: 0 !important;
}}


/* ==========================================================
   NAVIGATION HOVER
   ========================================================== */

[data-testid="stSidebar"] .stButton > button:hover {{
    background-color: {COLORS["sidebar_hover"]} !important;

    color: {COLORS["sidebar_text"]} !important;

    border-color: transparent !important;

    box-shadow: none !important;
}}

[data-testid="stSidebar"] .stButton > button:focus {{
    box-shadow: none !important;
}}


/* ==========================================================
   ACTIVE NAVIGATION BUTTON
   ========================================================== */

[data-testid="stSidebar"]
.stButton > button[kind="primary"] {{
    background-color: {COLORS["sidebar_active"]} !important;

    color: {COLORS["sidebar_active_text"]} !important;

    border-color: transparent !important;

    font-weight: 600 !important;
}}

[data-testid="stSidebar"]
.stButton > button[kind="primary"] p,

[data-testid="stSidebar"]
.stButton > button[kind="primary"] span,

[data-testid="stSidebar"]
.stButton > button[kind="primary"] svg {{
    color: {COLORS["sidebar_active_text"]} !important;
}}

[data-testid="stSidebar"]
.stButton > button[kind="primary"] p {{
    font-weight: 600 !important;
}}

[data-testid="stSidebar"]
.stButton > button[kind="primary"]:hover {{
    background-color: {COLORS["sidebar_active"]} !important;

    color: {COLORS["sidebar_active_text"]} !important;
}}


/* ==========================================================
   SIDEBAR DIVIDERS
   ========================================================== */

.sidebar-divider {{
    height: 1px;

    margin: 4px 2px;

    background-color: {COLORS["sidebar_border"]};

    opacity: 0.65;
}}


/* ==========================================================
   SIDEBAR FOOTER
   ========================================================== */

.sidebar-footer {{
    padding: 4px 8px;

    font-family: {FONT_FAMILY};

    font-size: 11px;
    font-weight: 400;

    line-height: 1.7;
    text-align: left;

    color: {COLORS["sidebar_muted"]};
}}

.sidebar-footer-title {{
    font-size: 12px;
    font-weight: 600;

    color: {COLORS["sidebar_text"]};

    margin-bottom: 3px;
}}

.sidebar-team-names {{
    font-size: 11px;
    font-weight: 500;

    color: {COLORS["sidebar_text"]};

    margin-top: 6px;

    line-height: 1.5;
}}


/* ==========================================================
   SIDEBAR SCROLLBAR
   ========================================================== */

[data-testid="stSidebar"] * {{
    scrollbar-width: thin;
    scrollbar-color: #95879E transparent;
}}


/* ==========================================================
   PAGE HEADER
   ========================================================== */

.page-header {{
    margin: 0 0 12px 0;

    padding: 20px 24px;

    border: 1px solid {COLORS["border"]};
    border-radius: 14px;

    background: linear-gradient(
        120deg,
        {COLORS["lavender"]},
        {COLORS["pink"]}
    );
}}

.page-header h1 {{
    margin: 0;
    padding: 0;

    font-size: 29px;
    font-weight: 600;

    color: {COLORS["dark"]};
}}

.page-header p {{
    margin: 6px 0 0 0;
    padding: 0;

    font-size: 13px;
    font-weight: 400;

    color: {COLORS["muted"]};
}}


/* ==========================================================
   TEMPORARY PAGE MESSAGE
   ========================================================== */

.page-placeholder {{
    padding: 16px 20px;

    border: 1px solid {COLORS["border"]};
    border-radius: 10px;

    background-color: {COLORS["surface"]};

    font-size: 13px;
    color: {COLORS["muted"]};
}}


/* ==========================================================
   METRIC CARDS
   ========================================================== */

[data-testid="stMetric"] {{
    padding: 18px;

    border: 1px solid {COLORS["border"]};
    border-radius: 12px;

    background: linear-gradient(
        135deg,
        {COLORS["lavender"]},
        {COLORS["pink"]}
    );

    box-shadow: 0 2px 8px rgba(73, 62, 80, 0.04);
}}

[data-testid="stMetricValue"] {{
    font-family: {FONT_FAMILY};

    font-weight: 700;
    color: {COLORS["heading"]};
}}

[data-testid="stMetricLabel"] {{
    color: {COLORS["muted"]};
}}


/* ==========================================================
   MAIN CONTENT BUTTONS
   ========================================================== */

[data-testid="stMain"] .stButton > button,
[data-testid="stMain"] .stDownloadButton > button {{
    border: 1px solid {COLORS["border"]};
    border-radius: 8px;

    background-color: {COLORS["surface"]};
    color: {COLORS["heading"]};

    font-weight: 500;
}}

[data-testid="stMain"] .stButton > button:hover,
[data-testid="stMain"] .stDownloadButton > button:hover {{
    background-color: {COLORS["lavender"]};

    border-color: {COLORS["primary"]};
}}

[data-testid="stMain"] .stButton > button[kind="primary"] {{
    background-color: {COLORS["heading"]};

    color: #FFFFFF;
}}


/* ==========================================================
   CONTENT TABS
   ========================================================== */

.stTabs [data-baseweb="tab-list"] {{
    gap: 8px;

    border-bottom: 1px solid {COLORS["border"]};
}}

.stTabs [data-baseweb="tab"] {{
    min-height: 40px;

    padding: 8px 14px;

    border-radius: 8px 8px 0 0;

    font-family: {FONT_FAMILY};
}}

.stTabs [aria-selected="true"] {{
    background-color: {COLORS["lavender"]};

    color: {COLORS["heading"]};
}}


/* ==========================================================
   TABLES
   ========================================================== */

[data-testid="stDataFrame"] {{
    border: 1px solid {COLORS["border"]};
    border-radius: 10px;

    overflow: hidden;
}}


/* ==========================================================
   EXPANDERS
   ========================================================== */

[data-testid="stExpander"] {{
    background-color: {COLORS["surface"]};

    border: 1px solid {COLORS["border"]};
    border-radius: 10px;
}}


/* ==========================================================
   PLOTLY CHARTS
   ========================================================== */

[data-testid="stPlotlyChart"] {{
    background-color: {COLORS["surface"]};

    border: 1px solid {COLORS["border"]};
    border-radius: 12px;

    padding: 10px;
}}


/* ==========================================================
   GENERAL CONTAINERS
   ========================================================== */

[data-testid="stVerticalBlockBorderWrapper"] {{
    border-radius: 12px;
}}

hr {{
    border-color: {COLORS["border"]};
}}


/* ==========================================================
   SECTION LABELS
   ========================================================== */

.section-label {{
    font-size: 11px;
    font-weight: 600;

    letter-spacing: 1.2px;
    text-transform: uppercase;

    color: {COLORS["heading"]};

    margin-bottom: 6px;
}}


/* ==========================================================
   INTERACTIVE TABLE CONTROL PANEL
   ========================================================== */

[class*="st-key-table_controls_"] {{
    background-color: #F7F1F7 !important;

    border-radius: 12px !important;
    border-color: #D8C9DE !important;
}}


/* ==========================================================
   FILTER AND SORT LABELS
   ========================================================== */

[class*="st-key-table_controls_"]
[data-testid="stWidgetLabel"] p {{
    color: #584461 !important;

    font-size: 12px !important;
    font-weight: 600 !important;
}}


/* ==========================================================
   SEARCH FIELD AND SELECTBOX
   ========================================================== */

[class*="st-key-table_controls_"]
[data-baseweb="input"],

[class*="st-key-table_controls_"]
[data-baseweb="select"] > div {{
    background: #FFFFFF !important;

    border: 1px solid #BCA8C5 !important;
    border-radius: 8px !important;
}}

[class*="st-key-table_controls_"]
[data-baseweb="input"]:focus-within,

[class*="st-key-table_controls_"]
[data-baseweb="select"]:focus-within > div {{
    border-color: #80638F !important;

    box-shadow: 0 0 0 2px #E5D6EB !important;
}}


/* ==========================================================
   TABLE CONTROL BUTTONS
   ========================================================== */

[class*="st-key-table_controls_"] button {{
    cursor: pointer;
    min-height: 40px;
}}

[class*="st-key-table_controls_"]
.stButton > button {{
    background: #FFFFFF !important;
    color: #614B6C !important;

    border: 1px solid #BEABC8 !important;
    border-radius: 8px !important;

    font-weight: 600 !important;
}}

[class*="st-key-table_controls_"]
.stButton > button:hover {{
    background: #EDE3F1 !important;

    border-color: #8F729D !important;
}}


/* ==========================================================
   ACTIVE ASCENDING / DESCENDING BUTTON
   ========================================================== */

[class*="st-key-table_controls_"]
.stButton > button[kind="primary"],

[class*="st-key-table_controls_"]
.stButton > button[data-testid="stBaseButton-primary"] {{
    background: #765886 !important;

    border-color: #765886 !important;

    color: #FFFFFF !important;
}}

[class*="st-key-table_controls_"]
.stButton > button[kind="primary"] *,

[class*="st-key-table_controls_"]
.stButton > button[data-testid="stBaseButton-primary"] * {{
    color: #FFFFFF !important;
}}


/* ==========================================================
   FILTER BUTTON
   ========================================================== */

[class*="st-key-table_filter_"]
[data-testid="stPopoverButton"] {{
    background: #765886 !important;

    color: #FFFFFF !important;

    border: 1px solid #765886 !important;
    border-radius: 8px !important;

    font-weight: 600 !important;

    box-shadow: 0 2px 4px rgba(73, 62, 80, 0.12);
}}

[class*="st-key-table_filter_"]
[data-testid="stPopoverButton"] * {{
    color: #FFFFFF !important;
}}

[class*="st-key-table_filter_"]
[data-testid="stPopoverButton"]:hover {{
    background: #654674 !important;
}}


/* ==========================================================
   COLUMN SELECTION BUTTON
   ========================================================== */

[class*="st-key-table_columns_"]
[data-testid="stPopoverButton"] {{
    background: #EBDDEB !important;

    color: #60476A !important;

    border: 1px solid #BBA3C3 !important;
    border-radius: 8px !important;

    font-weight: 600 !important;
}}

[class*="st-key-table_columns_"]
[data-testid="stPopoverButton"]:hover {{
    background: #E0CDE5 !important;

    border-color: #93749D !important;
}}


/* ==========================================================
   POPOVER DESIGN
   ========================================================== */

[data-testid="stPopoverBody"] {{
    background: #FAF7FB !important;

    border: 1px solid #D6C7DC;

    border-radius: 12px;
}}

[data-testid="stPopoverBody"]
[data-testid="stCheckbox"] label {{
    cursor: pointer;

    padding: 4px 0;
}}

[data-testid="stPopoverBody"]
[data-testid="stCheckbox"] label p {{
    color: #493E50 !important;

    font-size: 13px !important;
}}

[data-testid="stPopoverBody"]
[data-baseweb="select"] > div {{
    background: #FFFFFF !important;

    border: 1px solid #BCA8C5 !important;
    border-radius: 8px !important;
}}


/* ==========================================================
   SELECT ALL AND CLEAR BUTTONS
   ========================================================== */

[data-testid="stPopoverBody"]
.stButton > button {{
    background: #F0E5F1 !important;

    border: 1px solid #BBA3C3 !important;

    color: #60476A !important;

    border-radius: 8px !important;
}}


/* ==========================================================
   KEYBOARD FOCUS
   ========================================================== */

[class*="st-key-table_controls_"]
button:focus-visible,

[data-testid="stPopoverBody"]
button:focus-visible {{
    outline: 2px solid #765886 !important;

    outline-offset: 2px;
}}


/* ==========================================================
   RESPONSIVE LAYOUT
   ========================================================== */

@media (max-width: 768px) {{

    [data-testid="stMainBlockContainer"],
    .block-container {{
        padding-top: 12px !important;
        padding-left: 14px !important;
        padding-right: 14px !important;
    }}

    .page-header {{
        padding: 16px;
    }}

    .page-header h1 {{
        font-size: 23px;
    }}

}}

</style>
"""


# ============================================================
# THEME FUNCTIONS
# ============================================================

def apply_theme() -> None:
    """Apply the shared dashboard stylesheet."""

    st.html(GLOBAL_CSS)


def style_plotly(fig, height: int = 420):
    """Apply the GenomeLab theme to a Plotly figure."""

    fig.update_layout(
        template="plotly_white",
        height=height,

        paper_bgcolor=COLORS["surface"],
        plot_bgcolor=COLORS["surface"],

        font={
            "family": FONT_FAMILY,
            "size": 12,
            "color": COLORS["text"],
        },

        title_font={
            "size": 17,
            "color": COLORS["heading"],
        },

        colorway=CHART_COLORS,

        margin={
            "l": 30,
            "r": 30,
            "t": 55,
            "b": 30,
        },

        hoverlabel={
            "bgcolor": COLORS["surface"],
            "font_color": COLORS["dark"],
            "bordercolor": COLORS["border"],
        },

        legend={
            "bgcolor": "rgba(0,0,0,0)",
        },
    )

    fig.update_xaxes(
        gridcolor=COLORS["grid"],
        linecolor=COLORS["border"],
        zerolinecolor=COLORS["border"],
    )

    fig.update_yaxes(
        gridcolor=COLORS["grid"],
        linecolor=COLORS["border"],
        zerolinecolor=COLORS["border"],
    )

    return fig