"""Reusable interactive tables for the GenomeLab dashboard."""

from html import escape
from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.theme import COLORS, FONT_FAMILY


# ============================================================
# TABLE CONFIGURATION
# ============================================================

DEFAULT_TABLE_HEIGHT = 400
DEFAULT_DECIMAL_PRECISION = 4
DEFAULT_PAGE_SIZE = 25

PAGE_SIZE_OPTIONS = [10, 25, 50, 100, 250, 500]

CSV_ENCODING = "utf-8-sig"


# ============================================================
# CUSTOM EXCEPTION
# ============================================================

class TableError(Exception):
    """Raised when a dashboard table cannot be prepared."""


# ============================================================
# TABLE STYLES
# ============================================================

TABLE_CSS = f"""
<style>

.genome-table-title {{
    font-family: {FONT_FAMILY};
    font-size: 16px;
    font-weight: 600;
    color: {COLORS["heading"]};
    margin-bottom: 4px;
}}

.genome-table-description {{
    font-size: 12px;
    color: {COLORS["muted"]};
    line-height: 1.5;
    margin-bottom: 12px;
}}

.genome-table-summary {{
    font-size: 11px;
    color: {COLORS["muted"]};
    margin-top: 6px;
    margin-bottom: 6px;
}}

[data-testid="stDataFrame"] {{
    border: 1px solid {COLORS["border"]};
    border-radius: 10px;
    overflow: hidden;
}}

</style>
"""


def apply_table_styles() -> None:
    """Apply reusable table styles."""

    st.html(TABLE_CSS)


# ============================================================
# DATA VALIDATION
# ============================================================

def validate_table(
    data: pd.DataFrame,
    required_columns: list[str] | None = None,
) -> None:
    """Validate table data and required columns."""

    if not isinstance(data, pd.DataFrame):
        raise TableError(
            "Table data must be a pandas DataFrame."
        )

    if not data.columns.is_unique:
        raise TableError(
            "Table column names must be unique."
        )

    if required_columns:
        missing = [
            column
            for column in required_columns
            if column not in data.columns
        ]

        if missing:
            raise TableError(
                "Missing table columns: "
                + ", ".join(missing)
            )


# ============================================================
# TABLE SEARCH
# ============================================================

def search_table(
    data: pd.DataFrame,
    query: str,
    columns: list[str] | None = None,
) -> pd.DataFrame:
    """Search table records using case-insensitive text."""

    validate_table(data, columns)

    query = query.strip()

    if not query or data.empty:
        return data.copy()

    search_columns = (
        list(data.columns)
        if columns is None
        else columns
    )

    mask = pd.Series(
        False,
        index=data.index,
        dtype=bool,
    )

    for column in search_columns:
        values = data[column].astype("string")

        matches = values.str.contains(
            query,
            case=False,
            regex=False,
            na=False,
        )

        mask = mask | matches

    return data.loc[mask].copy()


# ============================================================
# CATEGORY FILTERING
# ============================================================

def filter_table(
    data: pd.DataFrame,
    filters: dict | None = None,
) -> pd.DataFrame:
    """Filter records using selected categorical values."""

    validate_table(data)

    result = data.copy()

    if not filters:
        return result

    for column, values in filters.items():
        validate_table(result, [column])

        if values is None:
            continue

        if isinstance(values, str):
            values = [values]

        if not values:
            continue

        result = result.loc[
            result[column].isin(values)
        ]

    return result.copy()


# ============================================================
# NUMERIC RANGE FILTERING
# ============================================================

def filter_numeric_range(
    data: pd.DataFrame,
    column: str,
    minimum: float | None = None,
    maximum: float | None = None,
) -> pd.DataFrame:
    """Filter records within a numeric interval."""

    validate_table(data, [column])

    if (
        minimum is not None
        and maximum is not None
        and minimum > maximum
    ):
        raise TableError(
            "Minimum cannot exceed maximum."
        )

    values = pd.to_numeric(
        data[column],
        errors="coerce",
    )

    mask = values.notna()

    if minimum is not None:
        mask = mask & (values >= minimum)

    if maximum is not None:
        mask = mask & (values <= maximum)

    return data.loc[mask].copy()


# ============================================================
# TABLE SORTING
# ============================================================

def sort_table(
    data: pd.DataFrame,
    column: str | None = None,
    ascending: bool = True,
) -> pd.DataFrame:
    """Sort table records by a selected column."""

    validate_table(data)

    if column is None:
        return data.copy()

    validate_table(data, [column])

    return data.sort_values(
        by=column,
        ascending=ascending,
        na_position="last",
        kind="stable",
    ).copy()


# ============================================================
# COLUMN SELECTION
# ============================================================

def select_table_columns(
    data: pd.DataFrame,
    columns: list[str] | None = None,
) -> pd.DataFrame:
    """Select columns without modifying the original table."""

    validate_table(data, columns)

    if columns is None:
        return data.copy()

    return data.loc[:, columns].copy()


# ============================================================
# PAGINATION
# ============================================================

def get_page_count(
    total_rows: int,
    page_size: int = DEFAULT_PAGE_SIZE,
) -> int:
    """Calculate the number of available table pages."""

    if page_size < 1:
        raise TableError(
            "Page size must be positive."
        )

    if total_rows < 0:
        raise TableError(
            "Row count cannot be negative."
        )

    return max(
        1,
        (total_rows + page_size - 1) // page_size,
    )


def paginate_table(
    data: pd.DataFrame,
    page: int = 1,
    page_size: int = DEFAULT_PAGE_SIZE,
) -> pd.DataFrame:
    """Return the records belonging to a selected page."""

    validate_table(data)

    page_count = get_page_count(
        len(data),
        page_size,
    )

    if not 1 <= page <= page_count:
        raise TableError(
            f"Page must be between 1 and {page_count}."
        )

    start = (page - 1) * page_size
    end = start + page_size

    return data.iloc[start:end].copy()


# ============================================================
# CSV EXPORT
# ============================================================

def dataframe_to_csv(
    data: pd.DataFrame,
    include_index: bool = False,
) -> bytes:
    """Convert a DataFrame into downloadable CSV bytes."""

    validate_table(data)

    return data.to_csv(
        index=include_index,
    ).encode(CSV_ENCODING)


# ============================================================
# COLUMN LABEL FORMATTING
# ============================================================

def format_column_name(column: str) -> str:
    """Convert internal column names into readable labels."""

    return (
        str(column)
        .replace("_", " ")
        .title()
    )


# ============================================================
# STREAMLIT COLUMN CONFIGURATION
# ============================================================

def build_column_config(
    data: pd.DataFrame,
    precision: int = DEFAULT_DECIMAL_PRECISION,
    labels: dict | None = None,
) -> dict:
    """Create display settings for table columns."""

    validate_table(data)

    if precision < 0:
        raise TableError(
            "Precision must be non-negative."
        )

    labels = labels or {}
    config = {}

    for column in data.columns:
        label = labels.get(
            column,
            format_column_name(column),
        )

        if pd.api.types.is_bool_dtype(data[column]):
            config[column] = st.column_config.CheckboxColumn(
                label=label,
            )

        elif pd.api.types.is_integer_dtype(data[column]):
            config[column] = st.column_config.NumberColumn(
                label=label,
                format="%d",
            )

        elif pd.api.types.is_float_dtype(data[column]):
            config[column] = st.column_config.NumberColumn(
                label=label,
                format=f"%.{precision}f",
            )

        elif pd.api.types.is_datetime64_any_dtype(data[column]):
            config[column] = st.column_config.DatetimeColumn(
                label=label,
            )

        else:
            config[column] = st.column_config.Column(
                label=label,
            )

    return config


# ============================================================
# TABLE HEADER
# ============================================================

def render_table_header(
    title: str = "",
    description: str = "",
) -> None:
    """Render a reusable table heading."""

    if title:
        st.html(
            f"""
            <div class="genome-table-title">
                {escape(title)}
            </div>
            """
        )

    if description:
        st.html(
            f"""
            <div class="genome-table-description">
                {escape(description)}
            </div>
            """
        )


# ============================================================
# TABLE SUMMARY
# ============================================================

def render_table_summary(
    visible_rows: int,
    total_rows: int,
    page: int | None = None,
    page_count: int | None = None,
) -> None:
    """Display record counts and pagination information."""

    summary = (
        f"Showing {visible_rows:,} "
        f"of {total_rows:,} records"
    )

    if page is not None and page_count is not None:
        summary += f" | Page {page} of {page_count}"

    st.html(
        f"""
        <div class="genome-table-summary">
            {escape(summary)}
        </div>
        """
    )


# ============================================================
# CSV DOWNLOAD BUTTON
# ============================================================

def render_csv_download(
    data: pd.DataFrame,
    filename: str,
    key: str,
    label: str = "Download CSV",
    include_index: bool = False,
) -> None:
    """Render a CSV download button."""

    filename = Path(filename).stem + ".csv"

    st.download_button(
        label=label,
        data=dataframe_to_csv(
            data,
            include_index=include_index,
        ),
        file_name=filename,
        mime="text/csv",
        icon=":material/download:",
        key=key,
        disabled=data.empty,
    )


# ============================================================
# BASIC TABLE
# ============================================================

def render_table(
    data: pd.DataFrame,
    title: str = "",
    description: str = "",
    height: int = DEFAULT_TABLE_HEIGHT,
    hide_index: bool = True,
    precision: int = DEFAULT_DECIMAL_PRECISION,
    column_labels: dict | None = None,
    column_config: dict | None = None,
) -> None:
    """Render a styled, read-only interactive table."""

    validate_table(data)
    apply_table_styles()

    render_table_header(
        title,
        description,
    )

    if data.empty:
        st.info("No records are available.")
        return

    config = build_column_config(
        data,
        precision=precision,
        labels=column_labels,
    )

    if column_config:
        config.update(column_config)

    st.dataframe(
        data,
        width="stretch",
        height=height,
        hide_index=hide_index,
        column_config=config,
    )

    render_table_summary(
        len(data),
        len(data),
    )


# ============================================================
# INTERACTIVE FILTER CONTROLS
# ============================================================

def render_filter_controls(
    data: pd.DataFrame,
    filter_columns: list[str],
    key: str,
) -> dict:
    """Render categorical filters for selected columns."""

    validate_table(
        data,
        filter_columns,
    )

    filters = {}

    if not filter_columns:
        return filters

    with st.expander(
        "Filters",
        expanded=False,
        icon=":material/filter_list:",
    ):

        for column in filter_columns:
            options = (
                data[column]
                .dropna()
                .unique()
                .tolist()
            )

            options = sorted(
                options,
                key=lambda value: str(value).lower(),
            )

            selected = st.multiselect(
                label=format_column_name(column),
                options=options,
                default=[],
                key=f"{key}_filter_{column}",
                placeholder="All values",
            )

            filters[column] = selected

    return filters


# ============================================================
# INTERACTIVE TABLE
# ============================================================

def render_interactive_table(
    data,
    key,
    title="",
    description="",
    search_columns=None,
    filter_columns=None,
    enable_search=True,
    enable_sort=True,
    enable_column_selection=True,
    enable_pagination=True,
    enable_download=True,
    filename="genomelab_table.csv",
    height=400,
    page_size=25,
    precision=4,
    hide_index=True,
    column_labels=None,
    column_config=None,
):
    """Render an interactive table with live filter and sort controls."""

    validate_table(data)
    apply_table_styles()
    render_table_header(title, description)

    if data.empty:
        st.info("No records available.")
        return data.copy()

    all_columns = list(data.columns)

    available_filters = [
        column
        for column in (filter_columns or [])
        if column in all_columns
    ]

    page_key = f"{key}_page"
    direction_key = f"{key}_direction"
    sort_key = f"{key}_sort_column"
    search_key = f"{key}_search"
    size_key = f"{key}_page_size"

    visibility_keys = {
        column: f"{key}_visible_{column}"
        for column in all_columns
    }

    # --------------------------------------------------------
    # CALLBACK FUNCTIONS
    # --------------------------------------------------------

    def first_page():
        st.session_state[page_key] = 1

    def set_direction(ascending):
        st.session_state[direction_key] = ascending
        first_page()

    def set_visibility(visible):
        for widget_key in visibility_keys.values():
            st.session_state[widget_key] = visible

        first_page()

    def reset_settings():

        if enable_search:
            st.session_state[search_key] = ""

        if enable_sort:
            st.session_state[sort_key] = None
            st.session_state[direction_key] = True

        for column in available_filters:
            st.session_state[
                f"{key}_filter_{column}"
            ] = []

        if enable_column_selection:
            set_visibility(True)

        if enable_pagination:
            st.session_state[size_key] = page_size

        first_page()

    def column_label(column):
        return (column_labels or {}).get(
            column,
            format_column_name(column),
        )

    if direction_key not in st.session_state:
        st.session_state[direction_key] = True

    query = ""
    filters = {}
    sort_column = None

    selected_columns = all_columns.copy()

    # --------------------------------------------------------
    # CONTROL PANEL
    # --------------------------------------------------------

    if (
        enable_search
        or available_filters
        or enable_sort
        or enable_column_selection
    ):

        with st.container(
            key=f"table_controls_{key}",
            border=True,
        ):

            # SEARCH

            if enable_search:
                query = st.text_input(
                    "Search records",
                    placeholder="Search records...",
                    key=search_key,
                    on_change=first_page,
                )

            # ACTION BUTTONS

            actions = []

            if available_filters:
                actions.append("filters")

            if enable_column_selection:
                actions.append("columns")

            actions.append("reset")

            action_columns = st.columns(len(actions))

            for action, slot in zip(
                actions,
                action_columns,
            ):

                with slot:

                    # FILTER POPOVER

                    if action == "filters":

                        with st.container(
                            key=f"table_filter_{key}"
                        ):

                            with st.popover(
                                "Filters",
                                icon=":material/filter_list:",
                                width="stretch",
                            ):

                                st.caption(
                                    "Choose values to include. "
                                    "Empty means all values."
                                )

                                for column in available_filters:

                                    options = sorted(
                                        data[column]
                                        .dropna()
                                        .unique()
                                        .tolist(),
                                        key=lambda value: str(value).lower(),
                                    )

                                    widget_key = (
                                        f"{key}_filter_{column}"
                                    )

                                    if widget_key in st.session_state:
                                        old = st.session_state[widget_key]

                                        valid = [
                                            value
                                            for value in old
                                            if value in options
                                        ]

                                        if valid != old:
                                            st.session_state[
                                                widget_key
                                            ] = valid

                                    filters[column] = st.multiselect(
                                        column_label(column),
                                        options=options,
                                        key=widget_key,
                                        placeholder="All values",
                                        on_change=first_page,
                                    )

                    # COLUMN SELECTION POPOVER

                    elif action == "columns":

                        with st.container(
                            key=f"table_columns_{key}"
                        ):

                            with st.popover(
                                "Columns",
                                icon=":material/view_column:",
                                width="stretch",
                            ):

                                st.caption(
                                    "Check the columns you want to display."
                                )

                                select_all, clear = st.columns(2)

                                select_all.button(
                                    "Select all",
                                    key=f"{key}_select_all",
                                    on_click=set_visibility,
                                    args=(True,),
                                    width="stretch",
                                )

                                clear.button(
                                    "Clear",
                                    key=f"{key}_clear_columns",
                                    on_click=set_visibility,
                                    args=(False,),
                                    width="stretch",
                                )

                                selected_columns = []

                                for column in all_columns:

                                    widget_key = visibility_keys[column]

                                    if widget_key not in st.session_state:
                                        st.session_state[
                                            widget_key
                                        ] = True

                                    if st.checkbox(
                                        column_label(column),
                                        key=widget_key,
                                        on_change=first_page,
                                    ):

                                        selected_columns.append(
                                            column
                                        )

                    # RESET BUTTON

                    else:

                        st.button(
                            "Reset",
                            icon=":material/restart_alt:",
                            key=f"{key}_reset",
                            on_click=reset_settings,
                            width="stretch",
                        )

            # ------------------------------------------------
            # SORTING CONTROLS
            # ------------------------------------------------

            if enable_sort:

                sort_field, order_field = st.columns(
                    [1, 1.3]
                )

                with sort_field:

                    if (
                        sort_key in st.session_state
                        and st.session_state[sort_key]
                        not in [None, *all_columns]
                    ):
                        st.session_state[sort_key] = None

                    sort_column = st.selectbox(
                        "Sort by",
                        options=[None, *all_columns],
                        format_func=lambda value: (
                            "Default order"
                            if value is None
                            else column_label(value)
                        ),
                        key=sort_key,
                        on_change=first_page,
                    )

                with order_field:

                    st.markdown("**Order**")

                    asc, desc = st.columns(2)

                    ascending = st.session_state[
                        direction_key
                    ]

                    asc.button(
                        "Ascending",
                        icon=":material/arrow_upward:",
                        type=(
                            "primary"
                            if ascending
                            else "secondary"
                        ),
                        key=f"{key}_ascending",
                        on_click=set_direction,
                        args=(True,),
                        width="stretch",
                    )

                    desc.button(
                        "Descending",
                        icon=":material/arrow_downward:",
                        type=(
                            "secondary"
                            if ascending
                            else "primary"
                        ),
                        key=f"{key}_descending",
                        on_click=set_direction,
                        args=(False,),
                        width="stretch",
                    )

            # ACTIVE FILTER SUMMARY

            active = sum(
                bool(values)
                for values in filters.values()
            )

            parts = []

            if available_filters:
                parts.append(
                    f"{active} active filter(s)"
                )

            if enable_column_selection:
                parts.append(
                    f"{len(selected_columns)} / "
                    f"{len(all_columns)} columns visible"
                )

            if parts:
                st.caption(" · ".join(parts))

    # --------------------------------------------------------
    # APPLY SEARCH AND FILTERS
    # --------------------------------------------------------

    result = search_table(
        data,
        query,
        search_columns,
    )

    result = filter_table(
        result,
        filters,
    )

    # --------------------------------------------------------
    # APPLY SORTING
    # --------------------------------------------------------

    if enable_sort:

        ascending = st.session_state[
            direction_key
        ]

        if sort_column is None and not ascending:

            result = result.iloc[::-1].copy()

        else:

            result = sort_table(
                result,
                sort_column,
                ascending,
            )

    # --------------------------------------------------------
    # APPLY COLUMN SELECTION
    # --------------------------------------------------------

    if not selected_columns:

        st.warning(
            "Select at least one column from Columns "
            "to display the table."
        )

        return result.iloc[:, :0].copy()

    result = select_table_columns(
        result,
        selected_columns,
    )

    if result.empty:
        st.info("No matching records found.")
        return result

    # --------------------------------------------------------
    # PAGINATION
    # --------------------------------------------------------

    displayed = result

    page = None
    page_count = None

    if enable_pagination:

        left, right = st.columns(2)

        sizes = sorted(
            set([
                *PAGE_SIZE_OPTIONS,
                page_size,
            ])
        )

        with left:

            current_size = st.selectbox(
                "Rows per page",
                options=sizes,
                index=sizes.index(page_size),
                key=size_key,
                on_change=first_page,
            )

        page_count = get_page_count(
            len(result),
            current_size,
        )

        if not (
            1
            <= st.session_state.get(page_key, 1)
            <= page_count
        ):

            st.session_state[page_key] = 1

        with right:

            page = st.number_input(
                "Page",
                min_value=1,
                max_value=page_count,
                step=1,
                key=page_key,
            )

        displayed = paginate_table(
            result,
            int(page),
            current_size,
        )

    # --------------------------------------------------------
    # DISPLAY TABLE
    # --------------------------------------------------------

    config = build_column_config(
        displayed,
        precision=precision,
        labels=column_labels,
    )

    if column_config:

        config.update({
            column: value
            for column, value in column_config.items()
            if column in displayed.columns
        })

    st.dataframe(
        displayed,
        width="stretch",
        height=height,
        hide_index=hide_index,
        column_config=config,
    )

    render_table_summary(
        len(displayed),
        len(result),
        page,
        page_count,
    )

    st.caption(
        f"Matching records: "
        f"{len(result):,} / {len(data):,}"
    )

    # --------------------------------------------------------
    # DOWNLOAD BUTTON
    # --------------------------------------------------------

    if enable_download:

        render_csv_download(
            result,
            filename=filename,
            key=f"{key}_download",
            include_index=not hide_index,
        )

    return result


# ============================================================
# MATRIX TABLE
# ============================================================

def render_matrix_table(
    matrix: pd.DataFrame,
    title: str = "",
    description: str = "",
    precision: int = 6,
    height: int = 500,
) -> None:
    """Render a matrix while preserving row and column labels."""

    validate_table(matrix)

    render_table(
        matrix,
        title=title,
        description=description,
        height=height,
        hide_index=False,
        precision=precision,
    )


# ============================================================
# KEY-VALUE TABLE
# ============================================================

def render_key_value_table(
    values: dict,
    title: str = "",
    description: str = "",
) -> None:
    """Render dictionary values as a two-column table."""

    data = pd.DataFrame({
        "Metric": [
            format_column_name(key)
            for key in values
        ],

        "Value": [
            str(value)
            for value in values.values()
        ],
    })

    render_table(
        data,
        title=title,
        description=description,
        height=min(
            400,
            40 + len(data) * 35,
        ),
    )