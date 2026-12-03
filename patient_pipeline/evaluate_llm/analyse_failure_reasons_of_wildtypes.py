import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import os

# Load the data
failures_df = pd.read_csv('/home/ukt.ad.local/kimastd1/Daten/wildtype_failure_basis.tsv', sep='\t')

# Extract the variant from the "Item" column
failures_df["variant"] = failures_df["Item"].astype(str).str.split("$").str[1]

# Define the classification function
def classify_variant(variant):
    variant_lower = variant.lower() if isinstance(variant, str) else ""
    if "amplification" in variant_lower or "deletion" in variant_lower:
        return "CNVs"
    elif "fusion" in variant_lower:  # will match both "fusion" and "fusions"
        return "Fusions"
    elif "oncogenic" in variant_lower:
        return "Noncoding Mutations"
    else:
        return "SSMs"

# Apply the function to classify each variant
failures_df["variant_type"] = failures_df["variant"].apply(classify_variant)

# Create the pie chart with lines
variant_counts = failures_df["variant_type"].value_counts()
fig, ax = plt.subplots(figsize=(10, 10))  # Made bigger to accommodate lines and labels

# Create pie chart without internal labels
wedges, texts = ax.pie(
    variant_counts,
    labels=None,
    autopct=None,  # Remove internal percentages
    startangle=90
)

# Add lines and labels pointing to each wedge
for i, (wedge, count) in enumerate(zip(wedges, variant_counts)):
    # Calculate the angle for the middle of each wedge
    angle = (wedge.theta1 + wedge.theta2) / 2
    original_angle_rad = np.radians(angle)
    
    # Add offset to make lines more angled for outer position only
    angle_offset = 15  # degrees
    if np.cos(original_angle_rad) > 0:  # Right side
        adjusted_angle = angle - angle_offset
    else:  # Left side
        adjusted_angle = angle + angle_offset
    
    adjusted_angle_rad = np.radians(adjusted_angle)
    
    # Calculate positions
    # Inner position (start of line, touches the actual pie piece)
    inner_x = 0.5 * np.cos(original_angle_rad)
    inner_y = 0.5 * np.sin(original_angle_rad)
    
    # Outer position (end of line, where text will be) - use different distances
    if i % 2 == 0:  # Every other label gets extended further to avoid overlap
        outer_distance = 1.3
    else:
        outer_distance = 1.1
    
    outer_x = outer_distance * np.cos(adjusted_angle_rad)
    outer_y = outer_distance * np.sin(adjusted_angle_rad)
    
    # Draw simple line
    ax.plot([inner_x, outer_x], [inner_y, outer_y], 
            color='black', linewidth=1)
    
    # Add text at the end of the line
    percentage = 100 * count / sum(variant_counts)
    label_text = f'{variant_counts.index[i]}: {percentage:.1f}%'
    
    # Adjust text alignment based on position
    ha = 'left' if outer_x > 0 else 'right'
    va = 'center'
    
    ax.text(outer_x, outer_y, label_text,
            horizontalalignment=ha,
            verticalalignment=va,
            fontsize=26)

plt.title('Wildtype Failure Reasons', size=28)

# Make sure the plot area is large enough to show the lines and labels
ax.set_xlim(-1.8, 1.8)
ax.set_ylim(-1.8, 1.8)

# Ensure plot directory exists
os.makedirs('./plots', exist_ok=True)

# Save the pie chart
plt.savefig('/home/ukt.ad.local/kimastd1/Daten/plots/wildtype_failure_reasons.png', bbox_inches='tight')
plt.close()