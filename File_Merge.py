def merge_files(*input_files, output_file):
    # Read file into {key: value} dictionary, preserving order of keys
    def read_file(file_path):
        data = {}
        order = []
        with open(file_path, 'r') as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) >= 2:
                    key, val = parts[0], parts[1]
                    data[key] = val
                    order.append(key)
        return data, order

    # Read first file to get ordering of keys
    first_data, key_order = read_file(input_files[0])
    data_dicts = [first_data] + [read_file(f)[0] for f in input_files[1:]]

    # Determine column width dynamically
    max_key_len = max(len(k) for k in key_order)
    max_val_len = max(
        max((len(v) for v in d.values()), default=2) for d in data_dicts
    )
    col_width = max(max_key_len, max_val_len) + 2

    # Write merged file
    with open(output_file, 'w') as out:
        # Header row with file names
        header = ["x_F"] + [f.split("/")[-1] for f in input_files]
        out.write("".join(h.ljust(col_width) for h in header) + "\n")

        # Write rows in the order of the first file
        for key in key_order:
            row = [key] + [d.get(key, "NA") for d in data_dicts]
            out.write("".join(val.ljust(col_width) for val in row) + "\n")


# Example usage
merge_files(
    "Eqn_14_Term1_sigmaDY_vs_xf.txt",
    "Eqn_14_Term2_a_sigmaDY_vs_xf.txt",
    "Eqn_14_Term2_b_sigmaDY_vs_xf.txt",
    "Eqn_14_Term2_c_sigmaDY_vs_xf.txt",
    "Eqn_14_Term2_d_sigmaDY_vs_xf.txt",
    "Eqn_14_Term2_e_sigmaDY_vs_xf.txt",
    "Eqn_14_Term3_a_sigmaDY_vs_xf.txt",
    "Eqn_14_Term3_b_sigmaDY_vs_xf.txt",
    "Eqn_14_Term3_c_sigmaDY_vs_xf.txt",
    output_file="Eqn_14_merged_output.txt"
)

