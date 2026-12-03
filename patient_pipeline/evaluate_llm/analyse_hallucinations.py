import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

# Load the data
df = pd.read_csv("/home/ukt.ad.local/kimastd1/Daten/hallucinated_variants.tsv")

# Extract the type from 'Item'
df["Type"] = df["Item"].astype(str).str.split("$").str[1]

# Group non-"wildtype" entries as "Other"
df["Type"] = df["Type"].apply(lambda x: "wildtype" if x == "wildtype" else "Other")

# Count categories
type_counts = df["Type"].value_counts()

# Define custom colors
colors = {
    "wildtype": "tomato",
    "Other": "#D1C0BE"
}
color_list = [colors[key] for key in type_counts.index]

# Create pie chart
fig, ax = plt.subplots(figsize=(7, 7))
wedges, texts = ax.pie(
    type_counts,
    labels=None,
    autopct=None,  # Remove autopct to eliminate internal labels
    startangle=90,
    colors=color_list
)

# Add arrows and labels pointing to each wedge
for i, (wedge, count) in enumerate(zip(wedges, type_counts)):
    # Calculate the angle for the middle of each wedge
    angle = (wedge.theta1 + wedge.theta2) / 2
    
    # Convert angle to radians
    angle_rad = np.radians(angle)
    
    # Calculate positions
    # Inner position (start of line, inside the pie piece)
    inner_x = 0.5 * np.cos(angle_rad)
    inner_y = 0.5 * np.sin(angle_rad)
    
    # Outer position (end of line, where text will be)
    outer_x = 1.3 * np.cos(angle_rad)
    outer_y = 1.3 * np.sin(angle_rad)
    
    # Draw simple line
    ax.plot([inner_x, outer_x], [inner_y, outer_y], 
            color='black', linewidth=1)
    
    # Add text at the end of the arrow
    percentage = 100 * count / sum(type_counts)
    label_text = f'{["Wildtype", "Other"][i]}: {percentage:.1f}%'  # Replace 'your_labels' with actual labels
    
    # Adjust text alignment based on position
    ha = 'left' if outer_x > 0 else 'right'
    va = 'center'
    
    ax.text(outer_x, outer_y, label_text,
            horizontalalignment=ha,
            verticalalignment=va,
            fontsize=26)

# Make sure the plot area is large enough to show the arrows and labels
ax.set_xlim(-1.8, 1.8)
ax.set_ylim(-1.8, 1.8)



# Add a legend with custom font sizes
###
#legend = ax.legend(
#    wedges,
#    type_counts.index,
#    title="Variant Type",
#    loc="lower center",
#    bbox_to_anchor=(0.5, -0.1),
#    ncol=2,  # Display legend items in one row
#    fontsize=20,  # font size for legend entries
#    title_fontsize=20  # This should set the title font size directly
#)

# Set the legend title font size using multiple approaches
ax.set_title("Variant Types of \n Hallucinated Variants", size=28, pad=2)

plt.tight_layout()
plt.savefig("/home/ukt.ad.local/kimastd1/Daten/plots/hallucinated_variants.png")