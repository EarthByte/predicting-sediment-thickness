
"""Total length of the passive margins that the workflow sees, through time.

Reconstructs the passive margin features (the files given to 'proximity_features_files' in
'01_generate_distance_grids.py') at each time and prints the summed length of those that exist then.

Use it to check that a set of passive margins covers the time range of a run. The length of
passive margin on Earth changes through time but does not vanish, so a total that falls steadily
back in time means margins are missing from the file. This is the case for the fixed COB line
segments shipped in 'input_data' before about 200 Ma (see "Which passive margins to use" in the README).

Works for both kinds of input:
    - COB line segments with plate IDs (reconstructed with the rotation model), and
    - passive margins generated from contoured continents, which are snapshots that each exist
      only at their own time and have a plate ID of zero.

Examples:

    python calc_passive_margin_lengths.py \\
        -r <plate model>/rotations.rot \\
        -m input_data/Global_EarthByte_GeeK07_COBLineSegments_2016_v4.gpmlz \\
        --max_time 250

    python calc_passive_margin_lengths.py \\
        -r <plate model>/rotations.rot \\
        -m <contouring output>/passive_margin_features.gpmlz \\
        --max_time 410 --time_step 10
"""

import argparse
import pygplates


def calc_passive_margin_lengths(rotation_filenames, proximity_filenames, min_time, max_time, time_step, anchor_plate_id=0):
    """Return a list of (time, total length in kms) of the passive margins that exist at each time."""

    rotation_model = pygplates.RotationModel(rotation_filenames)
    proximity_features = []
    for proximity_filename in proximity_filenames:
        proximity_features.extend(pygplates.FeatureCollection(proximity_filename))

    lengths = []
    time = min_time
    while time <= max_time:

        length_in_kms = 0

        # Reconstruct the proximity features that exist at the current 'time'.
        proximity_reconstructed_feature_geometries = []
        pygplates.reconstruct(proximity_features, rotation_model, proximity_reconstructed_feature_geometries, time,
                              anchor_plate_id=anchor_plate_id)

        for proximity_reconstructed_feature_geometry in proximity_reconstructed_feature_geometries:
            proximity_reconstructed_geometry = proximity_reconstructed_feature_geometry.get_reconstructed_geometry()

            try:
                length_in_kms += proximity_reconstructed_geometry.get_arc_length() * pygplates.Earth.mean_radius_in_kms
            except AttributeError:
                # Only polylines and polygons have the 'get_arc_length()' method.
                # Skip points and multipoints...
                continue

        lengths.append((time, length_in_kms))
        time += time_step

    return lengths


if __name__ == '__main__':

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-r', '--rotation_filenames', type=str, nargs='+', required=True,
                        metavar='rotation_filename', help='One or more rotation files.')
    parser.add_argument('-m', '--proximity_filenames', type=str, nargs='+', required=True,
                        metavar='proximity_filename',
                        help='One or more passive margin files (the same files given to '
                             '"proximity_features_files" in "01_generate_distance_grids.py").')
    parser.add_argument('--min_time', type=float, default=0, help='Youngest time (Ma). Defaults to 0.')
    parser.add_argument('--max_time', type=float, default=230, help='Oldest time (Ma). Defaults to 230.')
    parser.add_argument('--time_step', type=float, default=1, help='Time step (Myr). Defaults to 1.')
    parser.add_argument('--anchor', type=int, default=0, dest='anchor_plate_id',
                        help='Anchor plate ID. Does not change the lengths. Defaults to 0.')
    args = parser.parse_args()

    print('{:<10} {:<10}'.format('Age(Ma)', 'Length(Kms)'))
    for time, length_in_kms in calc_passive_margin_lengths(
            args.rotation_filenames, args.proximity_filenames,
            args.min_time, args.max_time, args.time_step, args.anchor_plate_id):
        print('{:<10.0f} {:<10.2f}'.format(time, length_in_kms))
