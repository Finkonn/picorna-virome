import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go

st.set_page_config(page_title="Cluster browser", layout="wide")

import os

APP_DIR = os.path.dirname(os.path.abspath(__file__))
CSV_PATH = os.path.join(APP_DIR, "clusters_members_normalized.csv")

@st.cache_data
def load():
    df = pd.read_csv(CSV_PATH)
    df["cluster_number"]    = df["cluster_number"].astype(int)
    df["n_seqs_in_cluster"] = df["n_seqs_in_cluster"].astype(int)
    for col in ("country", "sublocation", "year",
                "host_names_normalized", "host_class", "virus", "accession"):
        df[col] = df[col].fillna("NA").astype(str)
    df["is_genbank"] = df["is_genbank"].astype(bool)
    return df

@st.cache_data
def summary(df):
    g = df.groupby("cluster_number")
    return pd.DataFrame({
        "n_seqs":    g.size(),
        "n_bat":     g["host_class"].apply(lambda s: (s == "bat").sum()),
        "n_mammal":  g["host_class"].apply(lambda s: (s == "mammal").sum()),
        "n_unknown": g["host_class"].apply(lambda s: s.isin(["unknown", "other"]).sum()),
        "class_set": g["host_class"].apply(lambda s: frozenset(s)),
        "classes":   g["host_class"].apply(lambda s: ",".join(sorted(set(s)))),
    }).reset_index().sort_values("cluster_number")

df   = load()
summ = summary(df)

# ---------- helpers ----------
HOST_COL    = "host_names_normalized"
COUNTRY_COL = "country"
YEAR_COL    = "year"
CLASS_COL   = "host_class"
VIRUS_COL   = "virus"
SUB_COL     = "sublocation"

NA_COLOR = "#9ca3af"


def _normalize_na(series):
    """Coerce any null-ish values to the string 'NA'."""
    return (series.astype(str)
            .replace({"nan": "NA", "None": "NA", "": "NA", "NaN": "NA"})
            .fillna("NA"))


def _count_with_na(series, sort_numeric=False):
    """value_counts that always includes NA. If sort_numeric, numeric
    values come first (ascending), then other values (alphabetical),
    then NA last."""
    s = _normalize_na(series)
    vc = s.value_counts(dropna=False)
    if not sort_numeric:
        return vc
    years = sorted([y for y in vc.index if y.isdigit()])
    other = sorted([y for y in vc.index if not y.isdigit() and y != "NA"])
    tail  = ["NA"] if "NA" in vc.index else []
    return vc.reindex(years + other + tail).dropna()


def distribution_bar_chart(series, color, height=360, title=None,
                           sort_numeric=False, top_n=None):
    """Horizontal bar chart with NA always shown, in grey, at the end."""
    vc = _count_with_na(series, sort_numeric=sort_numeric)

    # if too many categories, keep top N + always keep NA
    if top_n is not None and len(vc) > top_n:
        head = vc.drop(labels=["NA"], errors="ignore").head(top_n)
        if "NA" in vc.index:
            head = pd.concat([head, vc.loc[["NA"]]])
        vc = head

    # horizontal: category on y, count on x — newest/largest first from top
    order = list(vc.index)
    if sort_numeric:
        # keep numeric ascending so earliest at bottom, newest higher, NA bottom
        pass
    else:
        # descending by count for non-numeric categories
        order = list(vc.sort_values(ascending=True).index)  # bottom = largest
    vc = vc.reindex(order).dropna()

    d = vc.reset_index()
    d.columns = ["category", "n"]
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
        xaxis_title="sequences", yaxis_title=None,
        showlegend=False,
        title=title,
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


# ---------- sidebar ----------
st.sidebar.header("Filters")

class_filter = st.sidebar.multiselect(
    "Only clusters whose classes are exactly:",
    ["bat", "mammal", "unknown", "other"],
    default=[],
)
class_contains = st.sidebar.multiselect(
    "Only clusters that contain class(es):",
    ["bat", "mammal", "unknown", "other"],
    default=[],
    help="Keep clusters whose class set includes at least these classes "
         "(may contain others too).",
)
min_seqs = st.sidebar.slider(
    "Min sequences in cluster",
    int(summ["n_seqs"].min()), int(summ["n_seqs"].max()),
    int(summ["n_seqs"].min()),
)

st.sidebar.markdown("---")
st.sidebar.subheader("Cluster content filters")

all_hosts     = sorted(df[HOST_COL].unique().tolist())
all_countries = sorted(df[COUNTRY_COL].unique().tolist())
all_years     = sorted(df[YEAR_COL].unique().tolist())
all_viruses   = sorted(df[VIRUS_COL].unique().tolist())

host_filter = st.sidebar.multiselect(
    "Clusters containing host(s):", all_hosts, default=[],
    help="Keep clusters that contain at least one sequence with any of these hosts.",
)
country_filter = st.sidebar.multiselect(
    "Clusters containing country/countries:", all_countries, default=[],
    help="Keep clusters that contain at least one sequence from any of these countries.",
)
year_filter = st.sidebar.multiselect(
    "Clusters containing year(s):", all_years, default=[],
    help="Keep clusters that contain at least one sequence from any of these years.",
)
virus_filter = st.sidebar.multiselect(
    "Clusters containing virus(es):", all_viruses, default=[],
    help="Keep clusters that contain at least one sequence with any of these viruses.",
)

view = summ.copy()
if class_filter:
    view = view[view["class_set"] == frozenset(class_filter)]
if class_contains:
    view = view[view["class_set"] >= frozenset(class_contains)]
view = view[view["n_seqs"] >= min_seqs]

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

# ---------- header ----------
st.title("Cluster browser")
st.caption(f"{len(df)} sequences · {df['cluster_number'].nunique()} clusters · "
           f"{len(view)} shown")

# ---------- layout ----------
col_table, col_detail = st.columns([1, 1.7], gap="large")

with col_table:
    st.subheader("Clusters")
    display = view.drop(columns=["class_set"])
    event = st.dataframe(
        display,
        use_container_width=True,
        hide_index=True,
        height=760,
        on_select="rerun",
        selection_mode="single-row",
        column_config={
            "cluster_number": st.column_config.NumberColumn("C_N", format="C%d"),
        },
    )

selected_rows = event.selection.rows if event and event.selection else []


# =========================================================
# OVERVIEW MODE
# =========================================================
def overview_panel(df, view, class_filter):
    st.subheader("Overview")
    sub_view = df[df["cluster_number"].isin(view["cluster_number"])]

    # 1. top chart
    if class_filter:
        fig = px.histogram(view, x="n_seqs", nbins=30,
                           color_discrete_sequence=["#6b7280"])
        fig.update_layout(height=300, margin=dict(l=10, r=10, t=10, b=10),
                          xaxis_title="n_seqs in cluster",
                          yaxis_title="clusters", showlegend=False)
        st.markdown(
            f"**Cluster-size distribution** "
            f"({len(view)} clusters with classes = {', '.join(sorted(class_filter))})"
        )
        st.plotly_chart(fig, use_container_width=True, key="overview_size_hist")
    else:
        cls = view["classes"].value_counts().reset_index()
        cls.columns = ["classes", "n_clusters"]
        fig_cls = px.bar(cls, x="classes", y="n_clusters",
                         text="n_clusters", color_discrete_sequence=["#6b7280"])
        fig_cls.update_traces(textposition="outside", cliponaxis=False)
        fig_cls.update_layout(height=300, margin=dict(l=10, r=10, t=10, b=10),
                              xaxis_title=None, yaxis_title="clusters",
                              xaxis=dict(tickangle=-30), showlegend=False)
        st.markdown("**Clusters by host-class composition**")
        st.plotly_chart(fig_cls, use_container_width=True, key="overview_class_bar")

    # 2. distribution charts
    c1, c2, c3 = st.columns(3)
    with c1:
        st.plotly_chart(
            distribution_bar_chart(
                sub_view[HOST_COL], "#d97706", 420,
                title=f"Top hosts (n={len(sub_view)})",
                top_n=20,
            ),
            use_container_width=True,
            key="overview_host",
        )
    with c2:
        st.plotly_chart(
            distribution_bar_chart(
                sub_view[COUNTRY_COL], "#059669", 420,
                title=f"Top countries (n={len(sub_view)})",
                top_n=20,
            ),
            use_container_width=True,
            key="overview_country",
        )
    with c3:
        st.plotly_chart(
            distribution_bar_chart(
                sub_view[YEAR_COL], "#2563eb", 420,
                title=f"Years (n={len(sub_view)}, NA={na_count(sub_view[YEAR_COL])})",
                sort_numeric=True,
            ),
            use_container_width=True,
            key="overview_year",
        )
    # 3. virus distribution
    st.plotly_chart(
        distribution_bar_chart(
            sub_view[VIRUS_COL], "#9333ea",
            max(320, 20 * len(sub_view[VIRUS_COL].unique())),
            title=f"Top viruses (n={len(sub_view)})",
            top_n=20,
        ),
        use_container_width=True,
        key="overview_virus",
    )


# =========================================================
# CLUSTER MODE
# =========================================================
def cluster_panel(df, summ, picked):
    sub = df[df["cluster_number"] == picked]
    row = summ.loc[summ["cluster_number"] == picked].iloc[0]

    st.subheader(f"Cluster C{picked}")
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("sequences", int(row["n_seqs"]))
    m2.metric("bat / mammal", f"{row['n_bat']} / {row['n_mammal']}")
    m3.metric("countries", n_categories(sub[COUNTRY_COL]))
    m4.metric("years", n_categories(sub[YEAR_COL]))

    def panel(col, color, label, sort_numeric=False, height=360):
        st.markdown(f"### {label}")
        n_na  = na_count(sub[col])
        n_cat = n_categories(sub[col])
        st.caption(f"{n_cat} known {label.lower()} value(s) · "
                   f"{n_na} sequence(s) with unknown {label.lower()}")
        st.plotly_chart(
            distribution_bar_chart(sub[col], color, height,
                                   sort_numeric=sort_numeric),
            use_container_width=True,
            key=f"cluster_{picked}_{label.lower()}",   # ← unique per panel + cluster
        )

    r1c1, r1c2 = st.columns(2)
    with r1c1:
        panel(HOST_COL, "#d97706", "Host")
    with r1c2:
        panel(VIRUS_COL, "#9333ea", "Virus")

    r2c1, r2c2 = st.columns(2)
    with r2c1:
        panel(COUNTRY_COL, "#059669", "Country")
    with r2c2:
        panel(YEAR_COL, "#2563eb", "Year", sort_numeric=True)

    with st.expander("Member sequences"):
        st.dataframe(
            sub[["member_norm", "accession", "is_genbank",
                 COUNTRY_COL, SUB_COL, YEAR_COL, HOST_COL, CLASS_COL, VIRUS_COL]],
            use_container_width=True, hide_index=True,
        )


with col_detail:
    if len(view) == 0:
        st.info("No clusters match the filters.")
        st.stop()

    if selected_rows:
        picked = int(view.iloc[selected_rows[0]]["cluster_number"])
        cluster_panel(df, summ, picked)
    else:
        overview_panel(df, view, class_filter)

# =========================================================
# BOTTOM — top-10 stacked panel
# =========================================================
st.divider()
st.subheader("Top 10 clusters")

top10 = view.sort_values("n_seqs", ascending=False).head(10)
if len(top10) == 0:
    st.info("No clusters to show.")
    st.stop()

mode = st.radio("Stack by", ["host", "country", "year"],
                horizontal=True, key="top10_mode")

COL = {"host": HOST_COL, "country": COUNTRY_COL, "year": YEAR_COL}[mode]
COLORS = {"host": px.colors.qualitative.Set3,
          "country": px.colors.qualitative.Plotly,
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
    color = NA_COLOR if str(cat) == "NA" else COLORS[i % len(COLORS)]
    fig.add_trace(go.Bar(
        x=[f"C{c}" for c in d["cluster_number"]],
        y=d["n"], name=str(cat),
        marker_color=color,
    ))

fig.update_layout(
    barmode="stack", height=520,
    margin=dict(l=10, r=10, t=10, b=10),
    xaxis=dict(categoryorder="array",
               categoryarray=[f"C{c}" for c in order]),
    yaxis_title="sequences",
    legend_title=mode,
    legend=dict(orientation="v", x=1.02, y=1, xanchor="left"),
)
st.plotly_chart(fig, use_container_width=True, key="top10_stacked")