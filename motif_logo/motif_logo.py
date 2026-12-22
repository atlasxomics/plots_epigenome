new_data_signal()

w_text_output(content="""
# Motif Logo

Display CisBP motif logos for motifs present in the motif AnnData object.
""")

if not adata_g or adata_m is None:
    motif_logo_fig = None
    w_text_output(
        content="Motif data is not loaded...",
        appearance={"message_box": "warning"}
    )
    exit()

default_logo_genome = get_current_igv_genome()
motif_logo_genome = w_select(
    label="genome",
    options=("hg38", "mm10", "mm39", "rn6", "rn8"),
    default=default_logo_genome,
    appearance={
        "help_text": "Defaults to the Track Browser genome when available."
    }
)

logo_genome = motif_logo_genome.value
seqlogo_path = resolve_seqlogo_json_path(logo_genome)

if seqlogo_path is None:
    motif_logo_fig = None
    w_plot(source=motif_logo_fig)
    expected_filename = SEQLOGO_JSON_FILENAMES.get(logo_genome, f"seqlogo_{logo_genome}.json")
    w_text_output(
        content=(
            f"No motif logo JSON found for genome `{logo_genome}`. "
            f"Expected `{expected_filename}` in the notebook working directory."
        ),
        appearance={"message_box": "warning"}
    )
    exit()

try:
    motif_logos = get_available_motif_logos(available_motifs, logo_genome)
except Exception as e:
    motif_logo_fig = None
    w_plot(source=motif_logo_fig)
    w_text_output(
        content=f"Failed to load motif logos: {e}",
        appearance={"message_box": "warning"}
    )
    exit()

if len(motif_logos) == 0:
    motif_logo_fig = None
    w_plot(source=motif_logo_fig)
    w_text_output(
        content=(
            f"No overlapping motif logos were found for genome `{logo_genome}` "
            f"in `{seqlogo_path.name}`."
        ),
        appearance={"message_box": "warning"}
    )
    exit()

motif_logo_names = sorted(motif_logos.keys())

motif_logo_select = w_select(
    label="motif",
    options=tuple(motif_logo_names),
    default=motif_logo_names[0],
    appearance={
        "help_text": "Select a motif to display its sequence logo."
    }
)

motif_logo_mode = w_select(
    label="height mode",
    options=("information", "probability"),
    default="information",
    appearance={
        "help_text": "Use information content (bits) or raw probabilities for logo height."
    }
)

w_row(items=[motif_logo_select, motif_logo_mode])

selected_motif = motif_logo_select.value
selected_logo_df = motif_logos[selected_motif].copy()
logo_title = f"{selected_motif} ({logo_genome})"

motif_logo_fig = plot_motif_logo(
    selected_logo_df,
    title=logo_title,
    information_content=(motif_logo_mode.value == "information"),
)

motif_fig_plot = w_plot(source=motif_logo_fig)
