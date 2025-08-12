

import matplotlib.pyplot as plt

# Daten
sizes = [97.77, 2.23]
labels = ["Poisson calculation", "other calculations"]
colors = ["#0711A3", "#22ff0e86"]

# Diagramm erstellen (ohne Labels im Pie)
fig, ax = plt.subplots(figsize=(6, 6))
wedges, _, autotexts = ax.pie(
    sizes,
    colors=colors,
    autopct="%25.2f%%",
    startangle=90,
    textprops=dict(color="white", fontsize=10, weight="bold")
)


# Verschiebe die Beschriftung des kleinen Segments
#autotexts[1].set_x(autotexts[1].get_position()[0] - 0.1)

# Legende
ax.legend(
    wedges,
    labels,
    #title="Calculation type",
    loc="lower center",
    bbox_to_anchor=(0.5, -0.1),
    ncol=2
)

# Kreisform
ax.axis("equal")

# Titel
plt.title("Calculation-Time Distribution", fontsize=14, weight="bold", color="#070f80ff")

# Speichern
file_path = "./pie_chart_poisson.png"
plt.savefig(file_path, dpi=300, bbox_inches="tight")
plt.close()


file_path