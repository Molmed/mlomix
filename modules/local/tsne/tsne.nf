process TSNE {
    label 'process_single'
    scratch true

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/pip_glasbey_matplotlib_pandas_pruned:b7aa57ab40ac88be' :
        'community.wave.seqera.io/library/pip_glasbey_matplotlib_pandas_pruned:7899227bf8a60e88' }"

    input:
    val prefix
    path features_path
    path labels_file
    val transformed
    val class_colors_file
    val random_seed

    output:
    path "${prefix}.tsne.svg", emit: tsne_svg
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    #!/usr/bin/env python3

    import os
    import tempfile

    # Fix numba caching
    os.environ['NUMBA_CACHE_DIR'] = os.path.join(os.getcwd(), '.numba')
    os.makedirs(os.environ['NUMBA_CACHE_DIR'], exist_ok=True)

    # Fix matplotlib cache directory
    os.environ['MPLCONFIGDIR'] = os.path.join(os.getcwd(), '.matplotlib')
    os.makedirs(os.environ['MPLCONFIGDIR'], exist_ok=True)

    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib import colors as mcolors
    from sklearn.preprocessing import StandardScaler
    from sklearn.manifold import TSNE as SkTSNE
    import glasbey

    class FeaturesTsne():
        def __init__(self,
                    filename,
                    features_file,
                    transformed=False):
            self._filename = filename
            self._features_file = features_file
            self._FONT_SIZE = 15
            self._FIG_SIZE = (8, 8)

            # Read labels from tsv
            self._labels = pd.read_csv("${labels_file}", sep="\t", index_col=0)
            self._labels = self._labels.iloc[:, 0]
            self._transformed = transformed

        def run(self):
            # Load feature matrix
            data = pd.read_csv(self._features_file, index_col=0)

            if not self._transformed:
                data = data.T

            labels = self._labels

            # Align data and labels by common sample names
            common_samples = data.index.intersection(labels.index)
            if len(common_samples) == 0:
                raise ValueError(f"No common samples between data ({len(data)} rows) and labels ({len(labels)} rows)")

            data = data.loc[common_samples].sort_index()
            labels = labels.loc[common_samples].sort_index()

            # DNAm matrices can contain missing values after filtering; coerce and impute for t-SNE.
            data = data.apply(pd.to_numeric, errors='coerce')
            data = data.replace([np.inf, -np.inf], np.nan)

            # Drop samples/probes that are completely missing, then impute remaining missing values.
            data = data.dropna(axis=0, how='all')
            labels = labels.loc[data.index]
            data = data.dropna(axis=1, how='all')

            n_samples = data.shape[0]
            if n_samples < 4:
                plt.figure(figsize=self._FIG_SIZE)
                plt.axis('off')
                plt.text(
                    0.5,
                    0.5,
                    f"t-SNE skipped: at least 4 samples with non-missing values are required (found {n_samples})",
                    ha='center',
                    va='center',
                    wrap=True
                )
                plt.savefig(self._filename)
                plt.close()
                return
            if data.shape[1] < 1:
                raise ValueError("No usable features remain after removing all-missing columns")

            data = data.fillna(data.median(axis=0))
            data = data.fillna(0)

            palette = glasbey.create_palette(palette_size=len(labels.unique()))
            # If a class colors file is provided, read mappings (headerless TSV: class \t hex)
            class_colors_path = "${class_colors_file}"
            mapping = {}
            if class_colors_path and class_colors_path != "":
                try:
                    if os.path.exists(class_colors_path):
                        cc_df = pd.read_csv(class_colors_path, sep="\t", header=None, index_col=0)
                        cc_df = cc_df.astype(str)
                        mapping = dict(zip(cc_df.index.tolist(), cc_df.iloc[:, 0].tolist()))
                except Exception:
                    mapping = {}

            # Build colormap using provided mappings when available, fallback to glasbey palette
            colormap = {}
            palette_iter = iter(palette)
            for lbl in labels.unique():
                if lbl in mapping and mapping[lbl]:
                    colormap[lbl] = mapping[lbl]
                else:
                    try:
                        colormap[lbl] = next(palette_iter)
                    except StopIteration:
                        colormap[lbl] = '#000000'

            # Normalize and scale the data
            scaler = StandardScaler()
            scaled_data = scaler.fit_transform(data)

            # Adapt perplexity for small datasets while retaining the standard value for larger ones.
            perplexity = (n_samples - 1) // 3 if n_samples < 100 else 30

            # Apply t-SNE for dimensionality reduction
            reducer = SkTSNE(n_components=2,
                             perplexity=perplexity,
                             learning_rate='auto',
                             init='pca',
                             random_state=${random_seed})
            tsne_embedding = reducer.fit_transform(scaled_data)

            # Create a DataFrame for visualization
            tsne_df = pd.DataFrame(tsne_embedding, columns=['tSNE1', 'tSNE2'])
            tsne_df['Label'] = labels.values

            # Sort labels alphabetically
            sorted_labels = sorted(labels.unique())

            # Convert labels to a categorical type with the desired order
            tsne_df['Label'] = pd.Categorical(tsne_df['Label'], categories=sorted_labels, ordered=True)

            # Plot t-SNE
            plt.figure(figsize=(10, 8))

            def lighten_color(color, mix=0.35):
                rgb = np.array(mcolors.to_rgb(color))
                return mcolors.to_hex(rgb + (1.0 - rgb) * mix)

            def darken_color(color, mix=0.35):
                rgb = np.array(mcolors.to_rgb(color))
                return mcolors.to_hex(rgb * (1.0 - mix))

            for lbl in sorted_labels:
                subset = tsne_df[tsne_df['Label'] == lbl]
                dot_color = colormap[lbl]
                plt.scatter(
                    subset['tSNE1'],
                    subset['tSNE2'],
                    s=50,
                    c=dot_color,
                    edgecolors=darken_color(dot_color, 0.45),
                    linewidths=0.8,
                    label=lbl
                )
            plt.title('t-SNE')
            plt.legend(title='Label', bbox_to_anchor=(1.05, 1), loc='upper left')
            plt.xlabel('tSNE1')
            plt.ylabel('tSNE2')
            plt.tight_layout()

            plt.savefig(self._filename)

    transformed = True if "${transformed}" == "true" else False
    bu = FeaturesTsne(filename="${prefix}.tsne.svg",
                      features_file="${features_path}",
                      transformed=transformed)
    bu.run()

    # Create versions file
    import pandas
    import numpy
    import seaborn
    import matplotlib
    import sklearn
    import sys

    with open("versions.yml", "w") as f:
        f.write('"${task.process}":\\n')
        f.write(f'    python: "{sys.version.split()[0]}"\\n')
        f.write(f'    pandas: "{pandas.__version__}"\\n')
        f.write(f'    numpy: "{numpy.__version__}"\\n')
        f.write(f'    seaborn: "{seaborn.__version__}"\\n')
        f.write(f'    matplotlib: "{matplotlib.__version__}"\\n')
        f.write(f'    sklearn: "{sklearn.__version__}"\\n')
    """
}
