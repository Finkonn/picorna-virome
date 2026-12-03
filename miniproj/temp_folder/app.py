import pandas as pd
import streamlit as st
import plotly.express as px
from plotly.subplots import make_subplots
import plotly.graph_objects as go

st.set_page_config(page_title="Cluster browser", layout="wide")

# ---------- load ----------
@st.cache_data
def load():
    df = pd.read_csv("clusters_members_normalized_v2.csv")
    df["cluster_number"]    = df["cluster_number"].astype(int)
    df["n_seqs_in_cluster"] = df["n_seqs_in_cluster"].astype(int)
    for col in ("country_iso3", "year", "host", "host_names_normalized",
                "host_class", "Bat_Genus", "virus"):
        df[col] = df[col].fillna("NA").astype(str)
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
COUNTRY_COL = "country_iso3"
YEAR_COL    = "year"
CLASS_COL   = "host_class"
VIRUS_COL   = "virus"

# ---------- sidebar ----------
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

# content filters (host / country / year / virus)
st.sidebar.markdown("---")
st.sidebar.subheader("Cluster content filters")

all_hosts     = sorted(df[HOST_COL].unique().tolist())
all_countries = sorted(df[COUNTRY_COL].unique().tolist())
all_years     = sorted(df[YEAR_COL].unique().tolist())
all_viruses   = sorted(df[VIRUS_COL].unique().tolist())

host_filter = st.sidebar.multiselect(
    "Clusters containing host(s):",
    all_hosts,
    default=[],
    help="Keep clusters that contain at least one sequence with any of these hosts.",
)
country_filter = st.sidebar.multiselect(
    "Clusters containing country/countries:",
    all_countries,
    default=[],
    help="Keep clusters that contain at least one sequence from any of these countries.",
)
year_filter = st.sidebar.multiselect(
    "Clusters containing year(s):",
    all_years,
    default=[],
    help="Keep clusters that contain at least one sequence from any of these years.",
)
virus_filter = st.sidebar.multiselect(
    "Clusters containing virus(es):",
    all_viruses,
    default=[],
    help="Keep clusters that contain at least one sequence with any of these viruses.",
)

view = summ.copy()
if class_filter:
    view = view[view["class_set"] == frozenset(class_filter)]
if class_contains:
    view = view[view["class_set"] >= frozenset(class_contains)]
view = view[view["n_seqs"] >= min_seqs]

# apply content filters — keep clusters that match any selected value per field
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

# ---------- layout: table on the left, detail on the right ----------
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
# OVERVIEW MODE — no cluster selected
# =========================================================
def overview_panel(df, view, class_filter):
    st.subheader("Overview")

    sub_view = df[df["cluster_number"].isin(view["cluster_number"])]

    # ---- 1. top chart: class composition, or n_seqs distribution if filtered ----
    if class_filter:
        fig = px.histogram(
            view, x="n_seqs", nbins=30,
            color_discrete_sequence=["#6b7280"],
        )
        fig.update_layout(
            height=300, margin=dict(l=10, r=10, t=10, b=10),
            xaxis_title="n_seqs in cluster",
            yaxis_title="clusters",
            showlegend=False,
        )
        st.markdown(
            f"**Cluster-size distribution** "
            f"({len(view)} clusters with classes = {', '.join(sorted(class_filter))})"
        )
        st.plotly_chart(fig, use_container_width=True)
    else:
        cls = view["classes"].value_counts().reset_index()
        cls.columns = ["classes", "n_clusters"]
        fig_cls = px.bar(
            cls, x="classes", y="n_clusters",
            text="n_clusters", color_discrete_sequence=["#6b7280"],
        )
        fig_cls.update_traces(textposition="outside", cliponaxis=False)
        fig_cls.update_layout(
            height=300, margin=dict(l=10, r=10, t=10, b=10),
            xaxis_title=None, yaxis_title="clusters",
            xaxis=dict(tickangle=-30), showlegend=False,
        )
        st.markdown("**Clusters by host-class composition**")
        st.plotly_chart(fig_cls, use_container_width=True)

    # ---- 2. distribution charts ----
    c1, c2, c3 = st.columns(3)

    with c1:
        vc = sub_view[HOST_COL].value_counts().head(20).reset_index()
        vc.columns = ["host", "n"]
        fig = px.bar(vc, x="n", y="host", orientation="h",
                     color_discrete_sequence=["#d97706"])
        fig.update_layout(height=420, margin=dict(l=0, r=0, t=20, b=0),
                          yaxis=dict(autorange="reversed"),
                          xaxis_title="sequences", yaxis_title=None,
                          title=f"Top hosts (n={len(sub_view)})")
        st.plotly_chart(fig, use_container_width=True)

    with c2:
        vc = sub_view[COUNTRY_COL].value_counts().head(20).reset_index()
        vc.columns = ["country", "n"]
        fig = px.bar(vc, x="n", y="country", orientation="h",
                     color_discrete_sequence=["#059669"])
        fig.update_layout(height=420, margin=dict(l=0, r=0, t=20, b=0),
                          yaxis=dict(autorange="reversed"),
                          xaxis_title="sequences", yaxis_title=None,
                          title=f"Top countries (n={len(sub_view)})")
        st.plotly_chart(fig, use_container_width=True)

    with c3:
        vc = sub_view[YEAR_COL].value_counts().sort_index().reset_index()
        vc.columns = ["year", "n"]
        fig = px.bar(vc, x="year", y="n",
                     color_discrete_sequence=["#2563eb"])
        fig.update_layout(height=420, margin=dict(l=0, r=0, t=20, b=0),
                          xaxis_title=None, yaxis_title="sequences",
                          title=f"Years (n={len(sub_view)})")
        st.plotly_chart(fig, use_container_width=True)

    # ---- 3. overall virus distribution ----
    vc = sub_view[VIRUS_COL].value_counts().head(20).reset_index()
    vc.columns = ["virus", "n"]
    fig_virus = px.bar(
        vc, x="n", y="virus", orientation="h",
        color_discrete_sequence=["#9333ea"],
    )
    fig_virus.update_layout(
        height=max(320, 20 * len(vc)), margin=dict(l=0, r=0, t=20, b=0),
        yaxis=dict(autorange="reversed"),
        xaxis_title="sequences", yaxis_title=None,
        title=f"Top viruses (n={len(sub_view)})",
    )
    st.plotly_chart(fig_virus, use_container_width=True)

# =========================================================
# CLUSTER MODE — a cluster is selected
# =========================================================
def cluster_panel(df, summ, picked):
    sub = df[df["cluster_number"] == picked]
    row = summ.loc[summ["cluster_number"] == picked].iloc[0]

    st.subheader(f"Cluster C{picked}")
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("sequences", int(row["n_seqs"]))
    m2.metric("bat / mammal", f"{row['n_bat']} / {row['n_mammal']}")
    m3.metric("countries", sub[COUNTRY_COL].nunique())
    m4.metric("years", sub[YEAR_COL].nunique())

    def bar(series, xlabel, color, height=320):
        vc = series.value_counts().reset_index()
        vc.columns = [xlabel, "n"]
        fig = px.bar(vc, x=xlabel, y="n", text="n",
                     color_discrete_sequence=[color])
        fig.update_traces(textposition="outside", cliponaxis=False)
        fig.update_layout(
            height=height, margin=dict(l=10, r=10, t=10, b=10),
            xaxis_title=None, yaxis_title="sequences",
            showlegend=False, xaxis=dict(tickangle=-45),
        )
        return fig

    r1c1, r1c2 = st.columns(2)
    with r1c1:
        st.markdown("### Host")
        st.plotly_chart(bar(sub[HOST_COL], "host", "#d97706", 360),
                        use_container_width=True)
    with r1c2:
        st.markdown("### Virus")
        st.plotly_chart(bar(sub[VIRUS_COL], "virus", "#9333ea", 360),
                        use_container_width=True)

    r2c1, r2c2 = st.columns(2)
    with r2c1:
        st.markdown("### Country")
        st.plotly_chart(bar(sub[COUNTRY_COL], "country", "#059669", 360),
                        use_container_width=True)
    with r2c2:
        st.markdown("### Year")
        st.plotly_chart(bar(sub[YEAR_COL], "year", "#2563eb", 360),
                        use_container_width=True)

    with st.expander("Member sequences"):
        st.dataframe(
            sub[["member_norm", COUNTRY_COL, YEAR_COL, HOST_COL,
                 CLASS_COL, "Bat_Genus", "virus"]],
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
# BOTTOM — top-10 clusters stacked panel (always visible)
# =========================================================
st.divider()
st.subheader("Top 10 clusters")

top10 = view.sort_values("n_seqs", ascending=False).head(10)
if len(top10) == 0:
    st.info("No clusters to show.")
    st.stop()

mode = st.radio(
    "Stack by",
    ["host", "country", "year"],
    horizontal=True,
    key="top10_mode",
)

COL = {"host": HOST_COL, "country": COUNTRY_COL, "year": YEAR_COL}[mode]
COLORS = {"host": px.colors.qualitative.Set3,
          "country": px.colors.qualitative.Plotly,
          "year": px.colors.qualitative.T10}[mode]

order = top10["cluster_number"].tolist()
sub_top = df[df["cluster_number"].isin(order)].copy()

piv = (sub_top.groupby(["cluster_number", COL]).size()
       .reset_index(name="n"))

cat_order = (piv.groupby(COL)["n"].sum()
             .sort_values(ascending=False).index.tolist())

fig = go.Figure()
for i, cat in enumerate(cat_order):
    d = piv[piv[COL] == cat]
    fig.add_trace(go.Bar(
        x=[f"C{c}" for c in d["cluster_number"]],
        y=d["n"],
        name=str(cat),
        marker_color=COLORS[i % len(COLORS)],
    ))

fig.update_layout(
    barmode="stack",
    height=520,
    margin=dict(l=10, r=10, t=10, b=10),
    xaxis=dict(categoryorder="array",
               categoryarray=[f"C{c}" for c in order]),
    yaxis_title="sequences",
    legend_title=mode,
    legend=dict(orientation="v", x=1.02, y=1, xanchor="left"),
)
st.plotly_chart(fig, use_container_width=True)