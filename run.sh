
#!/bin/bash

output_dir="outputs_study"

# Define the parameter ranges
Ns=(10 100)
Ms=(5 20)
Rs=(100 1000)
Ps=(1 2)

echo "Running experiments..."
# Iterate through permutations
declare -i cdx=0
for n in "${Ns[@]}"; do
    for m in "${Ms[@]}"; do
        for r in "${Rs[@]}"; do
            for p in "${Ps[@]}"; do
                # Run Python script with parameters
                python main.py -n "$n" -m "$m" -r "$r" -p "$p" -o "$output_dir/output_N${n}M${m}R${r}P${p}"
                cdx=$((cdx + 1))
            done
        done
    done
done

echo "Analyzing results..."
# Run analysis
uv run python analysis.py -o "$output_dir" "$output_dir"/*