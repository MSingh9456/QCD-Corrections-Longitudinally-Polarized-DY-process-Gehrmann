def add_row_sums(input_file, output_file):
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        for line in infile:
            parts = line.strip().split()
            if len(parts) < 10:
                continue  # Skip malformed lines
            key = parts[0]
            try:
                # Convert columns 2–6 to float and compute sum
                values = list(map(float, parts[1:10]))
                row_sum = sum(values)
                # Format the output with consistent spacing
                formatted_line = f"{key:<15}" + "".join(f"{v:<15.6e}" for v in values) + f"{row_sum:<15.6e}\n"
                outfile.write(formatted_line)
            except ValueError:
                # Skip lines with non-numeric values
                continue

# Example usage
add_row_sums("Eqn_14_merged_output.txt", "Eqn_14_Final.txt")


