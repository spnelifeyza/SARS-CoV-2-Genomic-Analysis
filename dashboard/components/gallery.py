"""Reusable image galleries for the GenomeLab dashboard."""

from pathlib import Path
from html import escape

import streamlit as st

from dashboard.theme import COLORS, FONT_FAMILY

from dashboard.data_loader import (
    FIGURES_DIR,
    DataLoaderError,
    list_figures,
    list_figure_categories,
    load_image,
    get_file_information,
    format_filename,
    validate_stage,
)


# ============================================================
# GALLERY CONFIGURATION
# ============================================================

DEFAULT_COLUMNS = 2
DEFAULT_PAGE_SIZE = 6

PAGE_SIZE_OPTIONS = [
    4,
    6,
    8,
    12,
    24,
]

COLUMN_OPTIONS = [
    1,
    2,
    3,
    4,
]

CATEGORY_LABELS = {
    "amino_acid": "Amino Acid Analysis",
    "coordinate_mapping": "Coordinate Mapping",
    "diagrams": "Algorithm Diagrams",
    "frequency": "Mutation Frequency",
    "mutation_detection": "Mutation Detection",
    "region_analysis": "Genomic Region Analysis",
    "similarity": "Similarity Analysis",
    "statistics": "Statistical Analysis",
    "tables": "Visual Tables",
    "variant_comparison": "Variant Comparison",
    "dot_plots": "Sequence Dot Plots",
    "bootstrap": "Bootstrap Analysis",
    "conservation": "Conserved Regions",
    "distance_matrix": "Genetic Distance Matrices",
    "trees": "Phylogenetic Trees",
    "tree_comparison": "Tree Comparison",
}

IMAGE_MIME_TYPES = {
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".webp": "image/webp",
}


# ============================================================
# CUSTOM EXCEPTION
# ============================================================

class GalleryError(Exception):
    """Raised when a gallery cannot be prepared."""


# ============================================================
# GALLERY STYLES
# ============================================================

GALLERY_CSS = f"""
<style>

.genome-gallery-title {{
    font-family: {FONT_FAMILY};
    font-size: 16px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 4px;
}}

.genome-gallery-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    line-height: 1.5;
    margin-bottom: 10px;
}}

.genome-gallery-image-title {{
    font-size: 13px;
    font-weight: 600;
    color: {COLORS["heading"]};
    line-height: 1.5;
    overflow-wrap: anywhere;
}}

.genome-gallery-category {{
    display: inline-block;
    background-color: {COLORS["lavender"]};
    color: {COLORS["heading"]};
    padding: 3px 8px;
    border-radius: 5px;
    font-size: 10px;
    font-weight: 500;
    margin-top: 4px;
    margin-bottom: 6px;
}}

.genome-gallery-information {{
    font-size: 10px;
    color: {COLORS["muted"]};
    line-height: 1.5;
}}

.genome-gallery-summary {{
    font-size: 11px;
    color: {COLORS["muted"]};
    margin-top: 4px;
    margin-bottom: 8px;
}}

[data-testid="stImage"] img {{
    border-radius: 8px;
    object-fit: contain;
}}

</style>
"""


def apply_gallery_styles() -> None:
    """Apply shared gallery styles."""

    st.html(GALLERY_CSS)


# ============================================================
# CATEGORY FORMATTING
# ============================================================

def format_category(category: str) -> str:
    """Convert a directory name into a readable category."""

    if category == "general":
        return "General Figures"

    return CATEGORY_LABELS.get(
        category,
        category.replace("_", " ").title(),
    )


def get_image_category(
    path: str | Path,
    stage: str,
) -> str:
    """Determine the category of an analysis image."""

    stage = validate_stage(stage)

    stage_directory = (
        FIGURES_DIR / stage
    ).resolve()

    path = Path(path)

    if not path.is_absolute():
        path = stage_directory / path

    path = path.resolve()

    try:
        relative = path.relative_to(
            stage_directory
        )

    except ValueError as exc:

        raise GalleryError(
            f"Image is outside the {stage} directory."
        ) from exc

    if len(relative.parts) == 1:
        return "general"

    return relative.parts[0]


# ============================================================
# IMAGE SEARCH
# ============================================================

def search_images(
    images: list[Path],
    query: str = "",
) -> list[Path]:
    """Search images using their filenames."""

    query = query.strip().lower()

    if not query:
        return list(images)

    return [
        path
        for path in images
        if query in path.stem.lower()
        or query in format_filename(path).lower()
    ]


# ============================================================
# CATEGORY FILTERING
# ============================================================

def filter_images_by_category(
    images: list[Path],
    stage: str,
    categories: list[str] | None = None,
) -> list[Path]:
    """Filter analysis images by selected categories."""

    if not categories:
        return list(images)

    return [
        path
        for path in images
        if get_image_category(
            path,
            stage,
        ) in categories
    ]


# ============================================================
# IMAGE GROUPING
# ============================================================

def group_images_by_category(
    images: list[Path],
    stage: str,
) -> dict[str, list[Path]]:
    """Group images according to their analysis categories."""

    groups = {}

    for path in images:

        category = get_image_category(
            path,
            stage,
        )

        groups.setdefault(
            category,
            [],
        ).append(path)

    return dict(
        sorted(
            groups.items(),
            key=lambda item: item[0],
        )
    )


# ============================================================
# GALLERY INVENTORY
# ============================================================

def get_gallery_inventory(
    stage: str,
) -> dict[str, int]:
    """Count available images in each category."""

    images = list_figures(stage)

    groups = group_images_by_category(
        images,
        stage,
    )

    return {
        category: len(paths)
        for category, paths in groups.items()
    }


# ============================================================
# PAGINATION
# ============================================================

def get_gallery_page_count(
    total_images: int,
    page_size: int = DEFAULT_PAGE_SIZE,
) -> int:
    """Calculate the number of gallery pages."""

    if page_size < 1:
        raise GalleryError(
            "Page size must be positive."
        )

    if total_images < 0:
        raise GalleryError(
            "Image count cannot be negative."
        )

    return max(
        1,
        (total_images + page_size - 1)
        // page_size,
    )


def paginate_images(
    images: list[Path],
    page: int = 1,
    page_size: int = DEFAULT_PAGE_SIZE,
) -> list[Path]:
    """Return images belonging to a selected page."""

    page_count = get_gallery_page_count(
        len(images),
        page_size,
    )

    if not 1 <= page <= page_count:

        raise GalleryError(
            f"Page must be between 1 and {page_count}."
        )

    start = (page - 1) * page_size

    return images[
        start:start + page_size
    ]


# ============================================================
# IMAGE INFORMATION
# ============================================================

def get_image_details(
    path: str | Path,
    stage: str,
) -> dict:
    """Return display information for an image."""

    path = Path(path)

    if not path.is_absolute():
        path = FIGURES_DIR / validate_stage(stage) / path

    information = get_file_information(path)

    category = get_image_category(
        path,
        stage,
    )

    return {
        **information,

        "title": format_filename(path),

        "category": category,

        "category_label": format_category(
            category
        ),

        "mime": IMAGE_MIME_TYPES.get(
            path.suffix.lower(),
            "application/octet-stream",
        ),
    }


# ============================================================
# GALLERY HEADER
# ============================================================

def render_gallery_header(
    title: str = "",
    description: str = "",
) -> None:
    """Render the gallery title and description."""

    if title:

        st.html(
            f"""
            <div class="genome-gallery-title">
                {escape(title)}
            </div>
            """
        )

    if description:

        st.html(
            f"""
            <div class="genome-gallery-description">
                {escape(description)}
            </div>
            """
        )


# ============================================================
# SINGLE IMAGE CARD
# ============================================================

def render_image_card(
    path: str | Path,
    stage: str,
    key: str,
    show_category: bool = True,
    show_information: bool = False,
    enable_download: bool = True,
) -> None:
    """Render a single analysis image."""

    try:

        details = get_image_details(
            path,
            stage,
        )

        image_data = load_image(
            details["path"]
        )

    except (
        DataLoaderError,
        GalleryError,
        OSError,
    ) as exc:

        st.error(
            f"Unable to load image: {exc}"
        )

        return

    with st.container(border=True):

        st.html(
            f"""
            <div class="genome-gallery-image-title">
                {escape(details["title"])}
            </div>
            """
        )

        if show_category:

            st.html(
                f"""
                <div class="genome-gallery-category">
                    {escape(details["category_label"])}
                </div>
                """
            )

        st.image(
            image_data,
            use_container_width=True,
        )

        if show_information:

            st.html(
                f"""
                <div class="genome-gallery-information">

                    {escape(details["name"])}
                    |
                    {details["size_kb"]:,.2f} KB

                </div>
                """
            )

        if enable_download:

            st.download_button(
                label="Download image",
                data=image_data,
                file_name=details["name"],
                mime=details["mime"],
                icon=":material/download:",
                key=f"{key}_download",
                use_container_width=True,
            )


# ============================================================
# IMAGE GRID
# ============================================================

def render_image_grid(
    images: list[Path],
    stage: str,
    key: str,
    columns: int = DEFAULT_COLUMNS,
    show_category: bool = True,
    show_information: bool = False,
    enable_download: bool = True,
) -> None:
    """Render multiple images in a column grid."""

    if columns < 1:
        raise GalleryError(
            "Column count must be positive."
        )

    if not images:

        st.info(
            "No images are available."
        )

        return

    for start in range(
        0,
        len(images),
        columns,
    ):

        row_images = images[
            start:start + columns
        ]

        row_columns = st.columns(
            columns,
            gap="small",
        )

        for index, (column, path) in enumerate(
            zip(row_columns, row_images)
        ):

            with column:

                render_image_card(
                    path=path,
                    stage=stage,
                    key=f"{key}_{start + index}",
                    show_category=show_category,
                    show_information=show_information,
                    enable_download=enable_download,
                )


# ============================================================
# INTERACTIVE GALLERY
# ============================================================

def render_gallery(
    stage: str,
    key: str,
    title: str = "",
    description: str = "",
    category: str | None = None,
    columns: int = DEFAULT_COLUMNS,
    page_size: int = DEFAULT_PAGE_SIZE,
    enable_search: bool = True,
    enable_category_filter: bool = True,
    enable_layout_selection: bool = True,
    enable_pagination: bool = True,
    enable_download: bool = True,
    show_information: bool = False,
) -> None:
    """Render a searchable and filterable image gallery."""

    stage = validate_stage(stage)

    if columns < 1 or page_size < 1:
        raise GalleryError(
            "Columns and page size must be positive."
        )

    apply_gallery_styles()

    render_gallery_header(
        title,
        description,
    )

    # --------------------------------------------------------
    # Discover available images
    # --------------------------------------------------------

    images = list_figures(stage)

    if category is not None:

        images = filter_images_by_category(
            images,
            stage,
            [category],
        )

    total_images = len(images)

    if not images:

        st.info(
            "No analysis images are available."
        )

        return

    # --------------------------------------------------------
    # Search
    # --------------------------------------------------------

    if enable_search:

        query = st.text_input(
            "Search figures",
            placeholder="Enter a figure name...",
            key=f"{key}_search",
        )

        images = search_images(
            images,
            query,
        )

    # --------------------------------------------------------
    # Category filter
    # --------------------------------------------------------

    if (
        enable_category_filter
        and category is None
    ):

        available_categories = (
            list_figure_categories(stage)
        )

        if any(
            get_image_category(path, stage)
            == "general"
            for path in list_figures(stage)
        ):

            available_categories.insert(
                0,
                "general",
            )

        if len(available_categories) > 1:

            selected_categories = st.multiselect(
                "Figure categories",
                options=available_categories,
                default=[],
                format_func=format_category,
                placeholder="All categories",
                key=f"{key}_categories",
            )

            images = filter_images_by_category(
                images,
                stage,
                selected_categories,
            )

    # --------------------------------------------------------
    # Empty search results
    # --------------------------------------------------------

    filtered_count = len(images)

    if not images:

        st.info(
            "No figures match the selected filters."
        )

        return

    # --------------------------------------------------------
    # Layout selection
    # --------------------------------------------------------

    selected_columns = columns

    selected_page_size = page_size

    if enable_layout_selection:

        layout_col, size_col = st.columns(
            2,
            gap="small",
        )

        column_options = sorted(
            set([
                *COLUMN_OPTIONS,
                columns,
            ])
        )

        with layout_col:

            selected_columns = st.selectbox(
                "Gallery columns",
                options=column_options,
                index=column_options.index(
                    columns
                ),
                key=f"{key}_columns",
            )

        if enable_pagination:

            size_options = sorted(
                set([
                    *PAGE_SIZE_OPTIONS,
                    page_size,
                ])
            )

            with size_col:

                selected_page_size = st.selectbox(
                    "Figures per page",
                    options=size_options,
                    index=size_options.index(
                        page_size
                    ),
                    key=f"{key}_page_size",
                )

    # --------------------------------------------------------
    # Pagination
    # --------------------------------------------------------

    display_images = images

    page = 1

    page_count = 1

    if enable_pagination:

        page_count = get_gallery_page_count(
            filtered_count,
            selected_page_size,
        )

        page_key = f"{key}_page"

        if page_key in st.session_state:

            current_page = st.session_state[
                page_key
            ]

            if not 1 <= current_page <= page_count:

                st.session_state[
                    page_key
                ] = 1

        if page_count > 1:

            page = st.number_input(
                "Page",
                min_value=1,
                max_value=page_count,
                value=1,
                step=1,
                key=page_key,
            )

        display_images = paginate_images(
            images,
            page=int(page),
            page_size=selected_page_size,
        )

    # --------------------------------------------------------
    # Gallery summary
    # --------------------------------------------------------

    st.html(
        f"""
        <div class="genome-gallery-summary">

            Showing {len(display_images):,}
            of {filtered_count:,} matching figures

            | Total: {total_images:,}

            | Page {page} of {page_count}

        </div>
        """
    )

    # --------------------------------------------------------
    # Render image grid
    # --------------------------------------------------------

    render_image_grid(
        images=display_images,
        stage=stage,
        key=f"{key}_grid",
        columns=selected_columns,
        show_category=True,
        show_information=show_information,
        enable_download=enable_download,
    )


# ============================================================
# SINGLE FIGURE VIEWER
# ============================================================

def render_figure_viewer(
    stage: str,
    key: str,
    category: str | None = None,
    title: str = "",
    description: str = "",
) -> None:
    """Allow the user to select and view a single figure."""

    apply_gallery_styles()

    render_gallery_header(
        title,
        description,
    )

    images = list_figures(
        stage,
        category=category,
    )

    if not images:

        st.info(
            "No figures are available."
        )

        return

    selected_image = st.selectbox(
        "Select figure",
        options=images,
        format_func=lambda path: (
            f"{format_category(get_image_category(path, stage))}"
            f" — {format_filename(path)}"
        ),
        key=f"{key}_selected_figure",
    )

    render_image_card(
        path=selected_image,
        stage=stage,
        key=f"{key}_viewer",
        show_category=True,
        show_information=True,
        enable_download=True,
    )


# ============================================================
# ALGORITHM DIAGRAM GALLERY
# ============================================================

def render_algorithm_gallery(
    stage: str,
    key: str,
) -> None:
    """Display available algorithm and pipeline diagrams."""

    render_gallery(
        stage=stage,
        key=key,
        title="Algorithms & Workflow",
        description=(
            "Algorithm diagrams and pipeline workflows "
            "generated during genomic analysis."
        ),
        category="diagrams",
        columns=2,
        page_size=4,
        enable_category_filter=False,
    )


# ============================================================
# VISUAL TABLE GALLERY
# ============================================================

def render_visual_table_gallery(
    stage: str,
    key: str,
) -> None:
    """Display analysis tables exported as images."""

    render_gallery(
        stage=stage,
        key=key,
        title="Visual Summary Tables",
        description=(
            "Previously generated statistical "
            "and analytical summary tables."
        ),
        category="tables",
        columns=2,
        page_size=6,
        enable_category_filter=False,
    )