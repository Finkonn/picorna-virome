import os
import csv
import re

import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go

st.set_page_config(page_title="Cluster browser", layout="wide")

st.markdown(
    """
    <style>
      .block-container { padding-top: 0.6rem !important; padding-bottom: 0.5rem !important; }
      h1, h2, h3 { margin-top: 0.2rem !important; margin-bottom: 0.3rem !important; }
      [data-testid="stVerticalBlock"] > div:first-child { padding-top: 0 !important; }
    </style>
    """,
    unsafe_allow_html=True,
)

APP_DIR = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(APP_DIR, "clusters_members_normalized.csv")
EXPORT_DIR = os.path.join(APP_DIR)

NA_COLOR = "#9ca3af"
HOST_COL = "host_names_normalized"
COUNTRY_COL = "country"
SUB_COL = "sublocation"
YEAR_COL = "year"
CLASS_COL = "host_class"
VIRUS_COL = "virus"


# ---------- normalization helpers ----------
def norm(s):
    if s is None:
        return ""
    s = str(s).strip()
    s = s.replace("_", " ")
    s = re.sub(r"\s+", " ", s)
    return s


def norm_year(s):
    if s is None:
        return "NA"
    v = str(s).strip()
    if v in ("", "nan", "None", "NaN", "NA"):
        return "NA"
    try:
        f = float(v)
        if f.is_integer():
            return str(int(f))
    except ValueError:
        pass
    return v


def region_key(country, sublocation):
    c = norm(country)
    s = norm(sublocation)
    if not c and not s:
        return "NA"
    if not s or s == "NA":
        return f"{c}: NA" if c else "NA"
    if not c or c == "NA":
        return f"NA: {s}"
    return f"{c}: {s}"


def _normalize_na(series):
    return (series.astype(str)
            .replace({"nan": "NA", "None": "NA", "": "NA", "NaN": "NA"})
            .fillna("NA"))


def _region_label(r):
    return str(r).replace(",", ";")


# ---------- data ----------
@st.cache_data
def load():
    df = pd.read_csv(CSV_PATH)
    df["cluster_number"] = df["cluster_number"].astype(int)
    df["n_seqs_in_cluster"] = df["n_seqs_in_cluster"].astype(int)

    for col in ("country", "sublocation",
                HOST_COL, CLASS_COL, VIRUS_COL, "accession"):
        df[col] = df[col].fillna("NA").astype(str)

    df[YEAR_COL] = df[YEAR_COL].map(norm_year)
    df["is_genbank"] = df["is_genbank"].astype(bool)

    df["country_norm"] = df[COUNTRY_COL].map(norm)
    df["sublocation_norm"] = df[SUB_COL].map(norm)
    df["region"] = df["geo_location"].fillna("NA").astype(str).str.strip().replace("", "NA")
    return df


@st.cache_data
def summary(df):
    g = df.groupby("cluster_number")

    def year_range(s):
        y = pd.to_numeric(s, errors="coerce").dropna().astype(int)
        if len(y) == 0:
            return ""
        a, b = int(y.min()), int(y.max())
        return f"{a}-{b}" if a != b else str(a)

    out = pd.DataFrame({
        "n_seqs": g.size(),
        "n_countries": g[COUNTRY_COL].apply(
            lambda s: s.map(norm).replace("", pd.NA).replace("NA", pd.NA).nunique()),
        "n_regions": g["region"].apply(lambda s: s[s != "NA"].nunique()),
        "year_range": g[YEAR_COL].apply(year_range),
        "n_bat": g[CLASS_COL].apply(lambda s: (s == "bat").sum()),
        "n_mammal": g[CLASS_COL].apply(lambda s: (s == "mammal").sum()),
        "n_unknown": g[CLASS_COL].apply(lambda s: s.isin(["unknown", "other"]).sum()),
        "class_set": g[CLASS_COL].apply(lambda s: frozenset(s)),
        "classes": g[CLASS_COL].apply(lambda s: ",".join(sorted(set(s)))),
    }).reset_index().sort_values("cluster_number")
    return out


df = load()
summ = summary(df)


# ---------- chart helpers ----------
def _count_with_na(series, sort_numeric=False):
    s = _normalize_na(series)
    vc = s.value_counts(dropna=False)
    if not sort_numeric:
        return vc
    years = sorted([y for y in vc.index if y.isdigit()])
    other = sorted([y for y in vc.index if not y.isdigit() and y != "NA"])
    tail = ["NA"] if "NA" in vc.index else []
    return vc.reindex(years + other + tail).dropna()


def distribution_bar_chart(series, color, height=360, title=None,
                           sort_numeric=False, top_n=None,
                           label_transform=None):
    vc = _count_with_na(series, sort_numeric=sort_numeric)

    if top_n is not None and len(vc) > top_n:
        head = vc.drop(labels=["NA"], errors="ignore").head(top_n)
        if "NA" in vc.index:
            head = pd.concat([head, vc.loc[["NA"]]])
        vc = head

    order = list(vc.index)
    if not sort_numeric:
        order = list(vc.sort_values(ascending=True).index)
    vc = vc.reindex(order).dropna()

    d = vc.reset_index()
    d.columns = ["category", "n"]
    if label_transform is not None:
        d["category"] = d["category"].map(label_transform)
    d["is_na"] = d["category"] == "NA"

    fig = px.bar(
        d, x="n", y="category", orientation="h", text="n",
        color="is_na",
        color_discrete_map={True: NA_COLOR, False: color},
    )
    fig.update_traces(textposition="outside", cliponaxis=False)
    fig.update_layout(
        height=height,
        margin=dict(l=10, r=40, t=30 if title else 10, b=10),
        xaxis_title="Number of sequences", yaxis_title=None,
        showlegend=False, title=title,
        yaxis=dict(type="category"),
    )
    return fig


def na_count(series):
    return int((_normalize_na(series) == "NA").sum())


def n_categories(series, exclude_na=True):
    s = _normalize_na(series)
    v = s.nunique()
    if exclude_na and "NA" in s.unique():
        v -= 1
    return int(v)


# ---------- slider + number input pair ----------
def slider_with_input(label, min_v, max_v, default_v, key_prefix):
    sk = f"{key_prefix}_slider"
    nk = f"{key_prefix}_num"

    if sk not in st.session_state:
        st.session_state[sk] = int(default_v)
    if nk not in st.session_state:
        st.session_state[nk] = int(st.session_state[sk])

    def _on_slider():
        st.session_state[nk] = int(st.session_state[sk])

    def _on_num():
        v = int(st.session_state[nk])
        v = max(min_v, min(max_v, v))
        st.session_state[nk] = v
        st.session_state[sk] = v

    st.sidebar.markdown(f"**{label}**")
    c1, c2 = st.sidebar.columns([3, 1])
    with c1:
        st.slider(label, min_v, max_v, key=sk,
                  on_change=_on_slider, label_visibility="collapsed")
    with c2:
        st.number_input(label, min_value=min_v, max_value=max_v,
                        step=1, key=nk, on_change=_on_num,
                        label_visibility="collapsed")
    return int(st.session_state[sk])


# ---------- sidebar ----------
st.sidebar.header("Filters")

class_filter = st.sidebar.multiselect(
    "Only clusters whose classes are exactly:",
    ["bat", "mammal", "unknown", "other"], default=[])
class_contains = st.sidebar.multiselect(
    "Only clusters that contain class(es):",
    ["bat", "mammal", "unknown", "other"], default=[],
    help="Keep clusters whose class set includes at least these classes.")

st.sidebar.markdown("---")
st.sidebar.subheader("Criterion filtering")

min_seqs = slider_with_input(
    "Min sequences in cluster",
    int(summ["n_seqs"].min()), int(summ["n_seqs"].max()),
    int(summ["n_seqs"].min()), "crit_seqs")
min_countries = slider_with_input(
    "Min unique countries", 0, int(summ["n_countries"].max()), 0, "crit_countries")
min_regions = slider_with_input(
    "Min unique regions", 0, int(summ["n_regions"].max()), 0, "crit_regions")

st.sidebar.markdown("---")
st.sidebar.subheader("Cluster content filters")

all_hosts = sorted(df[HOST_COL].unique().tolist())
all_countries = sorted(df[COUNTRY_COL].unique().tolist())
all_years = sorted(df[YEAR_COL].unique().tolist())
all_viruses = sorted(df[VIRUS_COL].unique().tolist())

host_filter = st.sidebar.multiselect(
    "Clusters containing host(s):", all_hosts, default=[])
country_filter = st.sidebar.multiselect(
    "Clusters containing country/countries:", all_countries, default=[])
year_filter = st.sidebar.multiselect(
    "Clusters containing year(s):", all_years, default=[])
virus_filter = st.sidebar.multiselect(
    "Clusters containing virus(es):", all_viruses, default=[])

view = summ.copy()
if class_filter:
    view = view[view["class_set"] == frozenset(class_filter)]
if class_contains:
    view = view[view["class_set"] >= frozenset(class_contains)]
view = view[view["n_seqs"] >= min_seqs]
view = view[view["n_countries"] >= min_countries]
view = view[view["n_regions"] >= min_regions]

if host_filter:
    keep = df.loc[df[HOST_COL].isin(host_filter), "cluster_number"].unique()
    view = view[view["cluster_number"].isin(keep)]
if country_filter:
    keep = df.loc[df[COUNTRY_COL].isin(country_filter), "cluster_number"].unique()
    view = view[view["cluster_number"].isin(keep)]
if year_filter:
    keep = df.loc[df[YEAR_COL].isin(year_filter), "cluster_number"].unique()
    view = view[view["cluster_number"].isin(keep)]
if virus_filter:
    keep = df.loc[df[VIRUS_COL].isin(virus_filter), "cluster_number"].unique()
    view = view[view["cluster_number"].isin(keep)]

any_filter = any([
    class_filter, class_contains,
    min_seqs > int(summ["n_seqs"].min()),
    min_countries > 0, min_regions > 0,
    host_filter, country_filter, year_filter, virus_filter,
])

# ---------- header (centered) ----------
st.markdown(
    "<h1 style='text-align:center; margin:0 0 0.4rem 0;'>Cluster browser</h1>",
    unsafe_allow_html=True,
)

# ---------- layout ----------
col_table, col_detail = st.columns([1, 1.7], gap="large")

# init table key counter (for clearing selection)
if "table_key_n" not in st.session_state:
    st.session_state["table_key_n"] = 0

with col_table:
    st.subheader(
        f"Clusters ({len(df)} sequences, {df['cluster_number'].nunique()} clusters, "
        f"{len(view)} shown)"
    )

    display = view.drop(columns=["class_set", "classes"]).rename(columns={
        "cluster_number": "Cluster number",
        "n_seqs": "N sequences",
        "n_countries": "Countries",
        "n_regions": "Regions",
        "year_range": "Year range",
        "n_bat": "Bats",
        "n_mammal": "Mammals",
        "n_unknown": "Unknown",
    })

    event = st.dataframe(
        display,
        use_container_width=True,
        hide_index=True,
        height=1000,
        on_select="rerun",
        selection_mode="multi-row",
        key=f"cluster_table_{st.session_state['table_key_n']}",
        column_config={
            "Cluster number": st.column_config.NumberColumn("Cluster number",
                                                            format="C%d"),
        },
    )

    selected_rows = event.selection.rows if event and event.selection else []
    picked_nums = (view.iloc[selected_rows]["cluster_number"].astype(int).tolist()
                   if selected_rows else [])

# ---------- export / clear ----------
# ---------- export / clear ----------
with col_table:
    if picked_nums:
        b1, b2 = st.columns(2)
        with b1:
            if st.button("💾 Save selected", use_container_width=True):
                # read the raw CSV exactly as it is (same columns, same order)
                raw = pd.read_csv(CSV_PATH)
                raw["cluster_number"] = raw["cluster_number"].astype(int)

                sel = raw[raw["cluster_number"].isin(picked_nums)].copy()

                os.makedirs(EXPORT_DIR, exist_ok=True)
                out_path = os.path.join(EXPORT_DIR, "selected_clusters.csv")
                sel.to_csv(out_path, index=False)

                st.success(
                    f"Saved {len(picked_nums)} cluster(s), "
                    f"{len(sel)} row(s) -> {out_path}"
                )
        with b2:
            if st.button("Clear selection", use_container_width=True):
                st.session_state["table_key_n"] += 1
                st.rerun()

# =========================================================
# OVERVIEW
# =========================================================
def overview_panel(df, view, title=None, show_top_chart=False, show_members=True):
    if title:
        st.subheader(title)

    sub_view = df[df["cluster_number"].isin(view["cluster_number"])]

    # top chart — only when no filters are applied
    if show_top_chart:
        cls = view["classes"].value_counts().reset_index()
        cls.columns = ["classes", "n_clusters"]
        fig_cls = px.bar(cls, x="classes", y="n_clusters",
                         text="n_clusters", color_discrete_sequence=["#6b7280"])
        fig_cls.update_traces(textposition="outside", cliponaxis=False)
        fig_cls.update_layout(height=300, margin=dict(l=10, r=10, t=10, b=10),
                              xaxis_title=None, yaxis_title="clusters",
                              xaxis=dict(tickangle=-30), showlegend=False)
        st.markdown("**Clusters by host-class composition**")
        st.plotly_chart(fig_cls, use_container_width=True, key="ov_class_bar")

    # Cluster sequences — right after Overview title, before graphs
    if show_members:
        with st.expander("Cluster sequences"):
            seq_table = sub_view[[
                "cluster_number", "member_norm", "region",
                YEAR_COL, HOST_COL, CLASS_COL, VIRUS_COL
            ]].rename(columns={
                "cluster_number": "Cluster number",
                "member_norm": "Name",
                "region": "Region",
                YEAR_COL: "Year",
                HOST_COL: "Host",
                CLASS_COL: "Host class",
                VIRUS_COL: "Virus species",
            })
            st.dataframe(
                seq_table,
                use_container_width=True,
                hide_index=True,
            )

    c1, c2, c3 = st.columns(3)
    with c1:
        st.plotly_chart(
            distribution_bar_chart(sub_view[HOST_COL], "#d97706", 420,
                                   title="Host", top_n=20),
            use_container_width=True, key="ov_host")
    with c2:
        st.plotly_chart(
            distribution_bar_chart(sub_view[COUNTRY_COL], "#059669", 420,
                                   title="Country", top_n=20),
            use_container_width=True, key="ov_country")
    with c3:
        st.plotly_chart(
            distribution_bar_chart(sub_view[YEAR_COL], "#2563eb", 420,
                                   title="Year", sort_numeric=True),
            use_container_width=True, key="ov_year")

    st.plotly_chart(
        distribution_bar_chart(
            sub_view["region"], "#4C72B0",
            max(360, 22 * min(25, sub_view["region"].nunique()) + 60),
            title="Regions", top_n=25,
            label_transform=_region_label),
        use_container_width=True, key="ov_region")

    st.plotly_chart(
        distribution_bar_chart(sub_view[VIRUS_COL], "#9333ea",
                               max(320, 20 * len(sub_view[VIRUS_COL].unique())),
                               title="Virus", top_n=20),
        use_container_width=True, key="ov_virus")


with col_detail:
    if len(view) == 0:
        st.info("No clusters match the filters.")
        st.stop()

    if len(picked_nums) == 0:
        overview_panel(
            df, view,
            title=f"Overview of {view['cluster_number'].nunique()} clusters "
                  f"(N = {int(view['n_seqs'].sum())})",
            show_top_chart=(not any_filter),
            show_members=True,
        )
    else:
        sel_view = view[view["cluster_number"].isin(picked_nums)]
        overview_panel(
            df, sel_view,
            title=f"Overview of {len(picked_nums)} clusters "
                  f"(N = {int(sel_view['n_seqs'].sum())})",
            show_top_chart=False,
            show_members=True,
        )


# =========================================================
# BOTTOM — top-10 stacked panel
# =========================================================
st.divider()
st.subheader("Top 10 clusters")

top10 = view.sort_values("n_seqs", ascending=False).head(10)
if len(top10) == 0:
    st.info("No clusters to show.")
    st.stop()

mode = st.radio("Stack by", ["host", "country", "region", "year"],
                horizontal=True, key="top10_mode")

COL = {"host": HOST_COL, "country": COUNTRY_COL,
       "region": "region", "year": YEAR_COL}[mode]
COLORS = {"host": px.colors.qualitative.Set3,
          "country": px.colors.qualitative.Plotly,
          "region": px.colors.qualitative.Set2,
          "year": px.colors.qualitative.T10}[mode]

order = top10["cluster_number"].tolist()
sub_top = df[df["cluster_number"].isin(order)].copy()

if mode == "year":
    sub_top[YEAR_COL] = _normalize_na(sub_top[YEAR_COL])

piv = sub_top.groupby(["cluster_number", COL]).size().reset_index(name="n")
cat_order = (piv.groupby(COL)["n"].sum()
             .sort_values(ascending=False).index.tolist())

fig = go.Figure()
for i, cat in enumerate(cat_order):
    d = piv[piv[COL] == cat]
    label = str(cat)
    if mode == "region":
        label = _region_label(label)
    color = NA_COLOR if str(cat) == "NA" else COLORS[i % len(COLORS)]
    fig.add_trace(go.Bar(
        x=[f"C{c}" for c in d["cluster_number"]],
        y=d["n"], name=label,
        marker_color=color,
    ))

fig.update_layout(
    barmode="stack", height=520,
    margin=dict(l=10, r=10, t=10, b=10),
    xaxis=dict(categoryorder="array",
               categoryarray=[f"C{c}" for c in order]),
    yaxis_title="Number of sequences",
    legend_title=mode,
    legend=dict(orientation="v", x=1.02, y=1, xanchor="left"),
)
st.plotly_chart(fig, use_container_width=True, key="top10_stacked")