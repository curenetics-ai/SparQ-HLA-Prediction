"""Artificial dataset adapted from the IBM QVC/QNN tutorial.

This module generates a binary classification dataset consisting of
small images containing either a horizontal or vertical line.

The dataset is intended only for demonstrating the QML pipeline. It
should be replaced by the HLA dataset when that becomes available.
"""

import numpy as np


def generate_ibm_stripe_dataset(
    n_samples: int = 200,
    n_features: int = 8,
    vertical_size: int = 2,
    line_size: int = 2,
    random_seed: int | None = 42,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate an artificial horizontal-versus-vertical line dataset.

    Each sample represents a small image flattened into a numerical
    feature vector. Pixels forming a line are assigned the value
    pi/2. Background pixels are assigned random values in the interval
    [0, pi/4).

    Parameters
    ----------
    n_samples
        Number of artificial samples to generate.
    n_features
        Number of pixels, and therefore numerical features, in each
        sample.
    vertical_size
        Number of rows in the image.
    line_size
        Number of adjacent pixels forming the horizontal or vertical
        line.
    random_seed
        Random seed used to make the generated dataset reproducible.
        If `None`, the dataset may differ between runs.

    Returns
    -------
    X
        Feature matrix with shape `(n_samples, n_features)`.
    y
        Binary target vector with shape `(n_samples,)`. Horizontal
        lines are labelled `-1`, and vertical lines are labelled `+1`.

    Raises
    ------
    ValueError
        If the dataset dimensions are invalid.
    """

    # -----------------------------------------------------------------
    # Validate the dataset configuration
    # -----------------------------------------------------------------

    if n_samples < 2:
        raise ValueError("n_samples must be at least 2.")

    if n_features < 2:
        raise ValueError("n_features must be at least 2.")

    if vertical_size < 1:
        raise ValueError("vertical_size must be at least 1.")

    if n_features % vertical_size != 0:
        raise ValueError(
            "n_features must be divisible by vertical_size."
        )

    horizontal_size = n_features // vertical_size

    if line_size < 1:
        raise ValueError("line_size must be at least 1.")

    if line_size > min(vertical_size, horizontal_size):
        raise ValueError(
            "line_size cannot exceed the smallest image dimension."
        )

    # Use a local random-number generator so that dataset generation
    # does not modify NumPy's global random state.
    rng = np.random.default_rng(random_seed)

    # Allocate the feature matrix and label vector.
    X = np.empty(
        shape=(n_samples, n_features),
        dtype=float,
    )

    y = np.empty(
        shape=n_samples,
        dtype=int,
    )

    # -----------------------------------------------------------------
    # Generate the artificial samples
    # -----------------------------------------------------------------

    for sample_index in range(n_samples):

        # Initialise the image using random background pixel values in
        # the interval [0, pi/4).
        image = rng.random(n_features) * np.pi / 4

        # Randomly select a horizontal (-1) or vertical (+1) line.
        label = int(rng.choice([-1, +1]))

        if label == -1:

            # Select the row and starting column of a horizontal line.
            row = int(rng.integers(vertical_size))
            start_column = int(
                rng.integers(horizontal_size - line_size + 1)
            )

            # Convert the two-dimensional position into indices in the
            # flattened feature vector.
            start_pixel = row * horizontal_size + start_column
            end_pixel = start_pixel + line_size

            image[start_pixel:end_pixel] = np.pi / 2

        else:

            # Select the column and starting row of a vertical line.
            column = int(rng.integers(horizontal_size))
            start_row = int(
                rng.integers(vertical_size - line_size + 1)
            )

            # Assign pi/2 to each pixel forming the vertical line.
            for offset in range(line_size):
                pixel = (
                    (start_row + offset) * horizontal_size
                    + column
                )

                image[pixel] = np.pi / 2

        X[sample_index] = image
        y[sample_index] = label

    return X, y


if __name__ == "__main__":
    # Run a small check when this file is executed directly.
    X_example, y_example = generate_ibm_stripe_dataset()

    N, M = X_example.shape

    print(f"Number of samples, N: {N}")
    print(f"Number of features, M: {M}")
    print(f"Feature matrix shape: {X_example.shape}")
    print(f"Target vector shape: {y_example.shape}")
    print(f"Class -1 samples: {np.sum(y_example == -1)}")
    print(f"Class +1 samples: {np.sum(y_example == +1)}")