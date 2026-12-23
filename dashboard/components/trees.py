"""Interactive phylogenetic tree components for GenomeLab."""

from pathlib import Path
from html import escape
import re
import math

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from Bio.Phylo.BaseTree import Tree

from dashboard.theme import (
    COLORS,
    FONT_FAMILY,
    VARIANT_COLORS,
    style_plotly,
)

from dashboard.data_loader import (
    DataLoaderError,
    list_trees,
    load_tree,
    format_filename,
)

from dashboard.components.downloads import (
    render_file_download,
)


# ============================================================
# TREE CONFIGURATION
# ============================================================

ALGORITHM_LABELS = {
    "nj": "Neighbor Joining",
    "upgma": "UPGMA",
}

DISTANCE_LABELS = {
    "p_distance": "p-distance",
    "jukes_cantor": "Jukes-Cantor",
}

VARIANT_ORDER = [
    "Reference",
    "Alpha",
    "Beta",
    "Gamma",
    "Delta",
    "Omicron",
    "Unknown",
]

UNKNOWN_COLOR = "#B8B3BC"

DEFAULT_TREE_HEIGHT = 750
MIN_TREE_HEIGHT = 400
MAX_TREE_HEIGHT = 1600


# ============================================================
# CUSTOM EXCEPTION
# ============================================================

class TreeError(Exception):
    """Raised when a phylogenetic tree cannot be displayed."""


# ============================================================
# TREE STYLES
# ============================================================

TREE_CSS = f"""
<style>

.genome-tree-title {{
    font-family: {FONT_FAMILY};
    font-size: 16px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 4px;
}}

.genome-tree-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    line-height: 1.5;
    margin-bottom: 12px;
}}

.genome-tree-information {{
    background-color: {COLORS["lavender"]};
    border: 1px solid {COLORS["border"]};
    border-radius: 9px;
    padding: 10px 14px;
    margin-bottom: 10px;
    font-size: 11px;
    color: {COLORS["muted"]};
    line-height: 1.7;
}}

</style>
"""


def apply_tree_styles() -> None:
    """Apply shared tree viewer styles."""

    st.html(TREE_CSS)


# ============================================================
# TREE FILE INFORMATION
# ============================================================

def get_tree_file_details(
    path: str | Path,
) -> dict:
    """Extract algorithm and distance model from a filename."""

    path = Path(path)

    name = path.stem.lower().replace("-", "_")

    if "upgma" in name:

        algorithm = "upgma"

    elif (
        re.search(r"(?:^|_)nj(?:_|$)", name)
        or "neighbor_joining" in name
    ):

        algorithm = "nj"

    else:

        algorithm = "unknown"

    if (
        "jukes_cantor" in name
        or re.search(r"(?:^|_)jc(?:_|$)", name)
    ):

        distance_model = "jukes_cantor"

    elif "p_distance" in name:

        distance_model = "p_distance"

    else:

        distance_model = "unknown"

    bootstrap = "bootstrap" in name

    return {
        "path": path,
        "filename": path.name,

        "algorithm": algorithm,

        "algorithm_label": ALGORITHM_LABELS.get(
            algorithm,
            "Unknown",
        ),

        "distance_model": distance_model,

        "distance_label": DISTANCE_LABELS.get(
            distance_model,
            "Unknown",
        ),

        "bootstrap": bootstrap,
    }


# ============================================================
# TREE INVENTORY
# ============================================================

def get_tree_inventory() -> pd.DataFrame:
    """Build an inventory of available Newick trees."""

    records = []

    for path in list_trees():

        details = get_tree_file_details(path)

        records.append({
            "File": details["filename"],
            "Algorithm": details["algorithm_label"],
            "Distance Model": details["distance_label"],
            "Bootstrap": details["bootstrap"],
            "Path": str(path),
        })

    return pd.DataFrame(
        records,
        columns=[
            "File",
            "Algorithm",
            "Distance Model",
            "Bootstrap",
            "Path",
        ],
    )


# ============================================================
# TREE FILE FILTERING
# ============================================================

def filter_tree_files(
    algorithm: str | None = None,
    distance_model: str | None = None,
    bootstrap: bool | None = None,
) -> list[Path]:
    """Filter available trees by construction settings."""

    files = []

    for path in list_trees():

        details = get_tree_file_details(path)

        if (
            algorithm is not None
            and details["algorithm"] != algorithm.lower()
        ):

            continue

        if (
            distance_model is not None
            and details["distance_model"]
            != distance_model.lower()
        ):

            continue

        if (
            bootstrap is not None
            and details["bootstrap"] != bootstrap
        ):

            continue

        files.append(path)

    return files


# ============================================================
# VARIANT IDENTIFICATION
# ============================================================

def identify_variant(
    sequence_name: str | None,
    variant_mapping: dict[str, str] | None = None,
) -> str:
    """Identify the variant associated with a tree leaf."""

    if not sequence_name:

        return "Unknown"

    name = str(sequence_name).strip()

    if variant_mapping and name in variant_mapping:

        mapped = str(
            variant_mapping[name]
        ).strip().title()

        if mapped in VARIANT_ORDER:

            return mapped

    normalized = name.lower()

    if any(
        value in normalized
        for value in [
            "reference",
            "wuhan",
            "nc_045512",
        ]
    ):

        return "Reference"

    for variant in VARIANT_ORDER[1:-1]:

        pattern = (
            r"(?<![a-z])"
            + variant.lower()
            + r"(?![a-z])"
        )

        if re.search(pattern, normalized):

            return variant

    return "Unknown"


def get_tree_variant_color(
    variant: str,
) -> str:
    """Return the shared color of a variant."""

    return VARIANT_COLORS.get(
        variant.title(),
        UNKNOWN_COLOR,
    )


# ============================================================
# TREE VALIDATION
# ============================================================

def validate_tree(tree: Tree) -> None:
    """Validate the basic structure of a phylogenetic tree."""

    if not isinstance(tree, Tree):

        raise TreeError(
            "Invalid phylogenetic tree object."
        )

    terminals = tree.get_terminals()

    if not terminals:

        raise TreeError(
            "The tree contains no terminal nodes."
        )

    names = [
        leaf.name
        for leaf in terminals
    ]

    if any(not name for name in names):

        raise TreeError(
            "The tree contains unnamed terminal nodes."
        )

    if len(names) != len(set(names)):

        raise TreeError(
            "Duplicate terminal names were detected."
        )

    for clade in tree.find_clades():

        length = clade.branch_length

        if (
            length is not None
            and not math.isfinite(length)
        ):

            raise TreeError(
                "Invalid branch length detected."
            )


# ============================================================
# TREE STATISTICS
# ============================================================

def get_tree_statistics(
    tree: Tree,
    variant_mapping: dict[str, str] | None = None,
) -> dict:
    """Calculate structural statistics for a tree."""

    validate_tree(tree)

    terminals = tree.get_terminals()
    internal_nodes = tree.get_nonterminals()

    branches = [
        clade.branch_length
        for clade in tree.find_clades()
        if clade is not tree.root
        and clade.branch_length is not None
    ]

    confidence_values = [
        float(clade.confidence)
        for clade in internal_nodes
        if clade is not tree.root
        and clade.confidence is not None
        and math.isfinite(float(clade.confidence))
    ]

    variant_counts = {
        variant: 0
        for variant in VARIANT_ORDER
    }

    for leaf in terminals:

        variant = identify_variant(
            leaf.name,
            variant_mapping,
        )

        variant_counts[variant] += 1

    return {
        "terminal_count": len(terminals),

        "internal_node_count": len(internal_nodes),

        "total_node_count": (
            len(terminals) + len(internal_nodes)
        ),

        "branch_count": (
            len(terminals) + len(internal_nodes) - 1
        ),

        "total_branch_length": sum(branches),

        "mean_branch_length": (
            sum(branches) / len(branches)
            if branches
            else None
        ),

        "negative_branch_count": sum(
            length < 0
            for length in branches
        ),

        "bootstrap_node_count": len(
            confidence_values
        ),

        "mean_bootstrap_support": (
            sum(confidence_values)
            / len(confidence_values)
            if confidence_values
            else None
        ),

        "minimum_bootstrap_support": (
            min(confidence_values)
            if confidence_values
            else None
        ),

        "maximum_bootstrap_support": (
            max(confidence_values)
            if confidence_values
            else None
        ),

        "variant_counts": variant_counts,
    }


# ============================================================
# TERMINAL NODE TABLE
# ============================================================

def get_terminal_table(
    tree: Tree,
    variant_mapping: dict[str, str] | None = None,
) -> pd.DataFrame:
    """Build a table containing terminal node information."""

    validate_tree(tree)

    records = []

    for leaf in tree.get_terminals():

        records.append({
            "Sequence": leaf.name,

            "Variant": identify_variant(
                leaf.name,
                variant_mapping,
            ),

            "Branch Length": leaf.branch_length,

            "Distance from Root": tree.distance(
                tree.root,
                leaf,
            ),
        })

    return pd.DataFrame(records)


# ============================================================
# TREE COORDINATE CALCULATION
# ============================================================

def calculate_tree_coordinates(
    tree: Tree,
    use_branch_lengths: bool = True,
) -> tuple[dict, dict]:
    """Calculate rectangular tree layout coordinates."""

    validate_tree(tree)

    x_coordinates = {
        tree.root: 0.0
    }

    def assign_x(parent):

        for child in parent.clades:

            if use_branch_lengths:

                length = (
                    child.branch_length
                    if child.branch_length is not None
                    else 0.0
                )

            else:

                length = 1.0

            x_coordinates[child] = (
                x_coordinates[parent] + length
            )

            assign_x(child)

    assign_x(tree.root)

    terminals = tree.get_terminals()

    y_coordinates = {
        leaf: float(index)
        for index, leaf in enumerate(
            terminals,
            start=1,
        )
    }

    def assign_y(clade):

        if clade in y_coordinates:

            return y_coordinates[clade]

        child_positions = [
            assign_y(child)
            for child in clade.clades
        ]

        y_coordinates[clade] = (
            min(child_positions)
            + max(child_positions)
        ) / 2

        return y_coordinates[clade]

    assign_y(tree.root)

    return x_coordinates, y_coordinates


# ============================================================
# TREE BRANCH SEGMENTS
# ============================================================

def build_branch_segments(
    tree: Tree,
    x_coordinates: dict,
    y_coordinates: dict,
) -> tuple[list, list]:
    """Build horizontal and vertical tree branch segments."""

    x_values = []
    y_values = []

    for parent in tree.get_nonterminals():

        children = parent.clades

        if not children:

            continue

        child_positions = [
            y_coordinates[child]
            for child in children
        ]

        parent_x = x_coordinates[parent]

        # Vertical connector
        x_values.extend([
            parent_x,
            parent_x,
            None,
        ])

        y_values.extend([
            min(child_positions),
            max(child_positions),
            None,
        ])

        # Horizontal branches
        for child in children:

            child_y = y_coordinates[child]

            x_values.extend([
                parent_x,
                x_coordinates[child],
                None,
            ])

            y_values.extend([
                child_y,
                child_y,
                None,
            ])

    return x_values, y_values


# ============================================================
# BOOTSTRAP LABEL FORMATTING
# ============================================================

def format_bootstrap_support(
    value: float | None,
) -> str:
    """Format an existing bootstrap support value."""

    if value is None:

        return ""

    value = float(value)

    if not math.isfinite(value):

        return ""

    return f"{value:g}"


# ============================================================
# INTERACTIVE TREE CREATION
# ============================================================

def create_tree_figure(
    tree: Tree,
    title: str = "",
    variant_mapping: dict[str, str] | None = None,
    use_branch_lengths: bool = True,
    show_bootstrap: bool = True,
    show_branch_lengths: bool = False,
    show_leaf_labels: bool = True,
    height: int = DEFAULT_TREE_HEIGHT,
) -> go.Figure:
    """Create an interactive rectangular phylogenetic tree."""

    validate_tree(tree)

    x_coordinates, y_coordinates = (
        calculate_tree_coordinates(
            tree,
            use_branch_lengths=use_branch_lengths,
        )
    )

    branch_x, branch_y = build_branch_segments(
        tree,
        x_coordinates,
        y_coordinates,
    )

    figure = go.Figure()

    # --------------------------------------------------------
    # Tree branches
    # --------------------------------------------------------

    figure.add_trace(
        go.Scatter(
            x=branch_x,
            y=branch_y,

            mode="lines",

            line=dict(
                color=COLORS["primary"],
                width=1.5,
            ),

            hoverinfo="skip",

            showlegend=False,

            name="Branches",
        )
    )

    # --------------------------------------------------------
    # Terminal nodes grouped by variant
    # --------------------------------------------------------

    terminals = tree.get_terminals()

    for variant in VARIANT_ORDER:

        leaves = [
            leaf
            for leaf in terminals
            if identify_variant(
                leaf.name,
                variant_mapping,
            ) == variant
        ]

        if not leaves:

            continue

        custom_data = [
            [
                leaf.name,
                variant,

                (
                    f"{leaf.branch_length:.8g}"
                    if leaf.branch_length is not None
                    else "N/A"
                ),

                f"{tree.distance(tree.root, leaf):.8g}",
            ]
            for leaf in leaves
        ]

        figure.add_trace(
            go.Scatter(
                x=[
                    x_coordinates[leaf]
                    for leaf in leaves
                ],

                y=[
                    y_coordinates[leaf]
                    for leaf in leaves
                ],

                mode=(
                    "markers+text"
                    if show_leaf_labels
                    else "markers"
                ),

                marker=dict(
                    size=8,

                    color=get_tree_variant_color(
                        variant
                    ),

                    line=dict(
                        width=0.7,
                        color=COLORS["surface"],
                    ),
                ),

                text=[
                    escape(leaf.name)
                    for leaf in leaves
                ],

                textposition="middle right",

                textfont=dict(
                    size=10,
                    color=COLORS["text"],
                ),

                customdata=custom_data,

                hovertemplate=(
                    "<b>%{customdata[0]}</b><br>"
                    "Variant: %{customdata[1]}<br>"
                    "Branch length: %{customdata[2]}<br>"
                    "Root distance: %{customdata[3]}"
                    "<extra></extra>"
                ),

                name=variant,

                cliponaxis=False,
            )
        )

    # --------------------------------------------------------
    # Internal nodes
    # --------------------------------------------------------

    internal_nodes = tree.get_nonterminals()

    figure.add_trace(
        go.Scatter(
            x=[
                x_coordinates[node]
                for node in internal_nodes
            ],

            y=[
                y_coordinates[node]
                for node in internal_nodes
            ],

            mode="markers",

            marker=dict(
                size=4,
                color=COLORS["primary"],
            ),

            customdata=[
                [
                    len(node.get_terminals()),

                    format_bootstrap_support(
                        node.confidence
                    ) or "N/A",
                ]
                for node in internal_nodes
            ],

            hovertemplate=(
                "<b>Internal node</b><br>"
                "Descendant genomes: %{customdata[0]}<br>"
                "Support: %{customdata[1]}"
                "<extra></extra>"
            ),

            showlegend=False,

            name="Internal Nodes",
        )
    )

    # --------------------------------------------------------
    # Bootstrap support labels
    # --------------------------------------------------------

    if show_bootstrap:

        for node in internal_nodes:

            if node is tree.root:

                continue

            label = format_bootstrap_support(
                node.confidence
            )

            if not label:

                continue

            figure.add_annotation(
                x=x_coordinates[node],
                y=y_coordinates[node],

                text=label,

                showarrow=False,

                xshift=-7,
                yshift=9,

                font=dict(
                    size=9,
                    color=COLORS["muted"],
                ),
            )

    # --------------------------------------------------------
    # Branch length labels
    # --------------------------------------------------------

    if show_branch_lengths:

        for parent in internal_nodes:

            for child in parent.clades:

                if child.branch_length is None:

                    continue

                midpoint = (
                    x_coordinates[parent]
                    + x_coordinates[child]
                ) / 2

                figure.add_annotation(
                    x=midpoint,

                    y=y_coordinates[child],

                    text=(
                        f"{child.branch_length:.3g}"
                    ),

                    showarrow=False,

                    yshift=9,

                    font=dict(
                        size=8,
                        color=COLORS["muted"],
                    ),
                )

    # --------------------------------------------------------
    # Figure styling
    # --------------------------------------------------------

    height = max(
        MIN_TREE_HEIGHT,
        min(MAX_TREE_HEIGHT, int(height)),
    )

    figure = style_plotly(
        figure,
        height=height,
    )

    figure.update_layout(
        title=title or None,

        hovermode="closest",

        dragmode="pan",

        margin=dict(
            l=25,
            r=180 if show_leaf_labels else 30,
            t=55 if title else 20,
            b=65,
        ),

        legend=dict(
            orientation="h",
            x=0,
            y=-0.12,
        ),
    )

    figure.update_yaxes(
        visible=False,

        autorange="reversed",

        showgrid=False,

        zeroline=False,
    )

    figure.update_xaxes(
        title=(
            "Genetic distance from displayed root"
            if use_branch_lengths
            else "Topological depth"
        ),

        showgrid=True,

        gridcolor=COLORS["grid"],

        zeroline=False,
    )

    x_min = min(x_coordinates.values())
    x_max = max(x_coordinates.values())

    span = x_max - x_min

    padding = (
        span * 0.05
        if span > 0
        else 0.01
    )

    figure.update_xaxes(
        range=[
            x_min - padding,
            x_max + padding,
        ]
    )

    return figure


# ============================================================
# TREE SELECTOR
# ============================================================

def render_tree_selector(
    key: str,
) -> Path | None:
    """Select a tree by algorithm and distance model."""

    files = list_trees()

    if not files:

        st.info(
            "No phylogenetic trees are available."
        )

        return None

    col1, col2, col3 = st.columns(
        3,
        gap="small",
    )

    with col1:

        algorithm = st.selectbox(
            "Algorithm",

            options=list(ALGORITHM_LABELS),

            format_func=lambda value: (
                ALGORITHM_LABELS[value]
            ),

            key=f"{key}_algorithm",
        )

    with col2:

        distance_model = st.selectbox(
            "Distance model",

            options=list(DISTANCE_LABELS),

            format_func=lambda value: (
                DISTANCE_LABELS[value]
            ),

            key=f"{key}_distance",
        )

    with col3:

        bootstrap = st.selectbox(
            "Bootstrap",

            options=[False, True],

            format_func=lambda value: (
                "With bootstrap"
                if value
                else "Without bootstrap"
            ),

            key=f"{key}_bootstrap",
        )

    matches = filter_tree_files(
        algorithm=algorithm,

        distance_model=distance_model,

        bootstrap=bootstrap,
    )

    if not matches:

        st.warning(
            "No tree matches the selected settings. "
            "Select a Newick file directly."
        )

        matches = files

    if len(matches) == 1:

        return matches[0]

    return st.selectbox(
        "Tree file",

        options=matches,

        format_func=format_filename,

        key=f"{key}_file",
    )


# ============================================================
# TREE STATISTICS DISPLAY
# ============================================================

def render_tree_statistics(
    tree: Tree,
    variant_mapping: dict[str, str] | None = None,
) -> None:
    """Display structural tree statistics."""

    statistics = get_tree_statistics(
        tree,
        variant_mapping,
    )

    mean_support = statistics[
        "mean_bootstrap_support"
    ]

    metrics = [
        (
            "Genomes",
            statistics["terminal_count"],
        ),
        (
            "Internal Nodes",
            statistics["internal_node_count"],
        ),
        (
            "Total Branch Length",
            f'{statistics["total_branch_length"]:.6f}',
        ),
        (
            "Mean Bootstrap Support",
            (
                f"{mean_support:.2f}"
                if mean_support is not None
                else "N/A"
            ),
        ),
    ]

    columns = st.columns(
        4,
        gap="small",
    )

    for column, (label, value) in zip(
        columns,
        metrics,
    ):

        with column:

            st.metric(
                label=label,
                value=value,
            )

    if statistics["negative_branch_count"] > 0:

        st.caption(
            f'{statistics["negative_branch_count"]} '
            "negative branch lengths are present in "
            "the original tree and have been preserved."
        )

    if statistics["variant_counts"]["Unknown"] > 0:

        st.caption(
            "Some leaf variants could not be identified. "
            "These leaves are displayed as Unknown."
        )


# ============================================================
# SINGLE TREE VIEWER
# ============================================================

def render_tree_viewer(
    path: str | Path,
    key: str,
    variant_mapping: dict[str, str] | None = None,
    show_statistics: bool = True,
    enable_download: bool = True,
) -> None:
    """Render a configurable phylogenetic tree viewer."""

    apply_tree_styles()

    try:

        tree = load_tree(path)

        validate_tree(tree)

        details = get_tree_file_details(path)

    except (
        DataLoaderError,
        TreeError,
    ) as exc:

        st.error(str(exc))

        return

    st.html(
        f"""
        <div class="genome-tree-information">

            <strong>
                {escape(details["filename"])}
            </strong>

            <br>

            Algorithm:
            {escape(details["algorithm_label"])}

            |

            Distance:
            {escape(details["distance_label"])}

            |

            Bootstrap:
            {"Yes" if details["bootstrap"] else "No"}

        </div>
        """
    )

    if show_statistics:

        render_tree_statistics(
            tree,
            variant_mapping,
        )

    with st.expander(
        "Tree display settings",
        expanded=False,
    ):

        col1, col2 = st.columns(2)

        with col1:

            layout = st.radio(
                "Tree layout",

                options=[
                    "Phylogram",
                    "Cladogram",
                ],

                key=f"{key}_layout",
            )

            show_bootstrap = st.checkbox(
                "Show bootstrap support",

                value=True,

                key=f"{key}_bootstrap_labels",
            )

            show_branch_lengths = st.checkbox(
                "Show branch lengths",

                value=False,

                key=f"{key}_branch_labels",
            )

        with col2:

            show_leaf_labels = st.checkbox(
                "Show genome names",

                value=True,

                key=f"{key}_leaf_labels",
            )

            height = st.slider(
                "Tree height",

                min_value=MIN_TREE_HEIGHT,

                max_value=MAX_TREE_HEIGHT,

                value=DEFAULT_TREE_HEIGHT,

                step=50,

                key=f"{key}_height",
            )

    figure = create_tree_figure(
        tree=tree,

        variant_mapping=variant_mapping,

        use_branch_lengths=(
            layout == "Phylogram"
        ),

        show_bootstrap=show_bootstrap,

        show_branch_lengths=show_branch_lengths,

        show_leaf_labels=show_leaf_labels,

        height=height,
    )

    st.plotly_chart(
        figure,

        use_container_width=True,

        key=f"{key}_plot",

        config={
            "displaylogo": False,

            "scrollZoom": True,

            "toImageButtonOptions": {
                "format": "png",
                "filename": Path(path).stem,
                "scale": 2,
            },
        },
    )

    with st.expander(
        "Terminal node information",
        expanded=False,
    ):

        terminal_table = get_terminal_table(
            tree,
            variant_mapping,
        )

        st.dataframe(
            terminal_table,

            hide_index=True,

            use_container_width=True,
        )

    if enable_download:

        render_file_download(
            path=path,

            key=f"{key}_download",

            label="Download Newick tree",
        )


# ============================================================
# INTERACTIVE TREE EXPLORER
# ============================================================

def render_tree_explorer(
    key: str,
    variant_mapping: dict[str, str] | None = None,
) -> None:
    """Render the main phylogenetic tree explorer."""

    apply_tree_styles()

    st.html(
        """
        <div class="genome-tree-title">
            Phylogenetic Tree Explorer
        </div>

        <div class="genome-tree-description">
            Explore evolutionary relationships using
            different tree construction algorithms
            and genetic distance models.
        </div>
        """
    )

    path = render_tree_selector(
        key=f"{key}_selector"
    )

    if path is None:

        return

    render_tree_viewer(
        path=path,

        key=f"{key}_viewer",

        variant_mapping=variant_mapping,
    )


# ============================================================
# SIDE-BY-SIDE TREE COMPARISON
# ============================================================

def render_tree_comparison(
    key: str,
    variant_mapping: dict[str, str] | None = None,
) -> None:
    """Compare two phylogenetic trees visually."""

    apply_tree_styles()

    files = list_trees()

    if len(files) < 2:

        st.info(
            "At least two trees are required."
        )

        return

    st.html(
        """
        <div class="genome-tree-title">
            Phylogenetic Tree Comparison
        </div>

        <div class="genome-tree-description">
            Compare tree topology and branch lengths
            across construction methods.
        </div>
        """
    )

    left, right = st.columns(2)

    with left:

        first_path = st.selectbox(
            "First tree",

            options=files,

            format_func=format_filename,

            key=f"{key}_first",
        )

    with right:

        second_path = st.selectbox(
            "Second tree",

            options=files,

            index=1,

            format_func=format_filename,

            key=f"{key}_second",
        )

    layout = st.radio(
        "Comparison layout",

        options=[
            "Phylogram",
            "Cladogram",
        ],

        horizontal=True,

        key=f"{key}_layout",
    )

    show_bootstrap = st.checkbox(
        "Show bootstrap support",

        value=True,

        key=f"{key}_bootstrap",
    )

    try:

        first_tree = load_tree(first_path)

        second_tree = load_tree(second_path)

        first_figure = create_tree_figure(
            first_tree,

            title=format_filename(first_path),

            variant_mapping=variant_mapping,

            use_branch_lengths=(
                layout == "Phylogram"
            ),

            show_bootstrap=show_bootstrap,
        )

        second_figure = create_tree_figure(
            second_tree,

            title=format_filename(second_path),

            variant_mapping=variant_mapping,

            use_branch_lengths=(
                layout == "Phylogram"
            ),

            show_bootstrap=show_bootstrap,
        )

    except (
        DataLoaderError,
        TreeError,
    ) as exc:

        st.error(str(exc))

        return

    # Apply a common horizontal scale.
    ranges = [
        first_figure.layout.xaxis.range,
        second_figure.layout.xaxis.range,
    ]

    common_range = [
        min(values[0] for values in ranges),
        max(values[1] for values in ranges),
    ]

    first_figure.update_xaxes(
        range=common_range
    )

    second_figure.update_xaxes(
        range=common_range
    )

    first_figure.update_layout(
        margin=dict(l=15, r=120, t=65, b=65)
    )

    second_figure.update_layout(
        margin=dict(l=15, r=120, t=65, b=65)
    )

    left, right = st.columns(2)

    with left:

        st.plotly_chart(
            first_figure,

            use_container_width=True,

            key=f"{key}_first_plot",
        )

    with right:

        st.plotly_chart(
            second_figure,

            use_container_width=True,

            key=f"{key}_second_plot",
        )

    first_stats = get_tree_statistics(
        first_tree,
        variant_mapping,
    )

    second_stats = get_tree_statistics(
        second_tree,
        variant_mapping,
    )

    comparison = pd.DataFrame([
        {
            "Metric": "Genomes",

            "First Tree": first_stats[
                "terminal_count"
            ],

            "Second Tree": second_stats[
                "terminal_count"
            ],
        },
        {
            "Metric": "Internal Nodes",

            "First Tree": first_stats[
                "internal_node_count"
            ],

            "Second Tree": second_stats[
                "internal_node_count"
            ],
        },
        {
            "Metric": "Total Branch Length",

            "First Tree": first_stats[
                "total_branch_length"
            ],

            "Second Tree": second_stats[
                "total_branch_length"
            ],
        },
        {
            "Metric": "Mean Bootstrap Support",

            "First Tree": first_stats[
                "mean_bootstrap_support"
            ],

            "Second Tree": second_stats[
                "mean_bootstrap_support"
            ],
        },
    ])

    st.dataframe(
        comparison,

        hide_index=True,

        use_container_width=True,
    )

    st.caption(
        "Visual comparison does not calculate "
        "topological equivalence. Robinson-Foulds "
        "and other comparison results are available "
        "in the generated analysis tables."
    )