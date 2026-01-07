
import re
import csv

def extract_clinvar_variants(html_content):
    """
    Extracts variant information (name, clinical significance, condition)
    from the provided ClinVar HTML content.
    """
    extracted_variants = []

    # Find the relevant section containing search results
    start_marker = "SEARCH RESULTS"
    end_marker = "Click to view in NCBI Gene"

    start_index = html_content.find(start_marker)
    end_index = html_content.find(end_marker)

    if start_index == -1 or end_index == -1:
        print("Could not find start or end marker for search results in the provided content.")
        return []

    search_results_text = html_content[start_index + len(start_marker):end_index].strip()

    # Remove header lines that appear between "Next >>" and the first variant
    search_results_text = re.sub(
        r"ITEMS: \d+ TO \d+ OF \d+.*?PAGE OF \d+.*?Next >Last >>.*?Variation\nGene\n(Protein Change)\nType\n(Consequence)\nConditionClassification, Review status\n",
        "",
        search_results_text,
        flags=re.DOTALL
    )

    # Split the content into individual variant blocks
    variant_blocks = re.split(r"Select item \d+\n", search_results_text)
    variant_blocks = [block.strip() for block in variant_blocks if block.strip()]

    for block in variant_blocks:
        lines = [line.strip() for line in block.split('\n') if line.strip()]

        name = "N/A"
        protein_change = "N/A"
        clinical_significance = "N/A"
        condition = "N/A"

        if not lines:
            continue

        # Extract Protein Change, which is our primary identifier
        for line in lines:
            protein_change_match = re.search(r"(p\.[A-Za-z0-9_]+)", line)
            if protein_change_match:
                protein_change = protein_change_match.group(1)
                break
        
        # If no protein change, use the first line as a general name
        if protein_change == "N/A":
            protein_change = lines[0]


        # Extract Clinical Significance and Condition
        sig_line_index = -1
        for i, line in enumerate(lines):
            sig_match = re.search(
                r"G(Pathogenic|Likely pathogenic|Uncertain significance|Likely benign|Benign|Conflicting classifications of pathogenicity|conflicting data from submitters)",
                line
            )
            if sig_match:
                clinical_significance = sig_match.group(1).replace("conflicting data from submitters", "Conflicting").replace("Conflicting classifications of pathogenicity", "Conflicting")
                sig_line_index = i
                break

        if sig_line_index != -1:
            # Search for condition on the line just before significance
            if sig_line_index > 0:
                potential_condition = lines[sig_line_index - 1]
                # Filter out common non-condition lines
                if not re.match(r"^(missense variant|synonymous variant|frameshift variant|inframe deletion|inframe insertion|splice acceptor variant|splice donor variant|stop gained)$", potential_condition, re.IGNORECASE) and "more" not in potential_condition:
                    condition = potential_condition

        extracted_variants.append({
            "name": protein_change,
            "clinical_significance": clinical_significance,
            "condition": condition
        })
    
    return extracted_variants

# --- Main execution ---
try:
    with open('clinvar_med12_gene.html', 'r', encoding='utf-8') as f:
        html_content = f.read()

    variants_data = extract_clinvar_variants(html_content)

    if variants_data:
        # Filter out large-scale variations that don't have a specific protein change
        filtered_data = [v for v in variants_data if v['name'].startswith('p.')]

        fieldnames = ['name', 'clinical_significance', 'condition']
        with open('clinvar_variants.csv', 'w', newline='', encoding='utf-8') as csvfile:
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(filtered_data)
        
        print(f"Successfully parsed and filtered ClinVar data. Saved {len(filtered_data)} variants to clinvar_variants.csv")
    else:
        print("No variants were extracted from the HTML file.")

except FileNotFoundError:
    print("Error: clinvar_med12_gene.html not found. Please ensure the file exists in the same directory.")
except Exception as e:
    print(f"An error occurred: {e}")
