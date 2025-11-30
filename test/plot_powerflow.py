import os
import numpy as np
import scipy
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import networkx as nx

from basic_powerflow.case import Case, Bus, Branch, BusType, BranchType
from basic_powerflow.alg.gauss import GaussSeidel
from basic_powerflow.alg.newton import NewtonRaphson

def format_label(s: complex):
    if s.imag < 0: return "{:.3f}-j{:.3f}".format(s.real, -s.imag)
    else: return "{:.3f}+j{:.3f}".format(s.real, s.imag)

if __name__ == '__main__':
    casefile = 'ieee14cdf.txt'
    # casefile = 'ieee118cdf.txt' # Use nx.DiGraph !

    solver = NewtonRaphson(tolerance=1e-6, max_iteration=100)

    path = os.path.join(os.path.dirname(__file__), '..', 'data', casefile)
    case = Case(path)
    [V, converged, iteration] = solver.solve(case)

    # Ploting
    bus_data = []
    branch_data = []
    label_from = {}
    label_to = {}
    edge_weights = []
    edge_labels = {}

    for bus in case.bus:
        bus_data.append((bus.number, {'type': bus.type}))

    for branch in case.branch:
        branch_data.append((branch.from_bus, branch.to_bus))
        label_from[(branch.from_bus, branch.to_bus)] = format_label(branch.flow_in)
        label_to[(branch.from_bus, branch.to_bus)] = format_label(-branch.flow_out)
        edge_weights.append((branch.flow_in + branch.flow_out).real / 2 / case.base_mva)
        if branch.type != BranchType.LINE:
            edge_labels[(branch.from_bus, branch.to_bus)] = 'T'

    color_list = [
        "#00FF00",
        "#FFFF00",
        "#FF0000"
    ]
    fig, ax = plt.subplots()
    cmap = LinearSegmentedColormap.from_list('', color_list, N=100)
    sm = plt.cm.ScalarMappable(cmap=cmap)

    graph = nx.Graph()
    graph.add_nodes_from(bus_data)
    graph.add_edges_from(branch_data)
    pos = nx.spring_layout(graph, seed=42)

    node_colors = []
    node_types = nx.get_node_attributes(graph, 'type')
    for node in graph.nodes():
        if node_types[node] == BusType.REF:
            node_colors.append('#fe98a7')
        elif node_types[node] == BusType.PV:
            node_colors.append('#c3d7fc')
        else: # PQ
            node_colors.append('#b0d097')

    for (u, v) in graph.edges():
        x1, y1 = pos[u]
        x2, y2 = pos[v]

        pos_A = (0.75*x1 + 0.25*x2, 0.75*y1 + 0.25*y2)
        pos_B = (0.25*x1 + 0.75*x2, 0.25*y1 + 0.75*y2)

        plt.text(
            pos_A[0], pos_A[1], label_from[(u,v)],
            color='black', ha='center', va='center', fontsize=8, fontweight=200
        )
        plt.text(
            pos_B[0], pos_B[1], label_to[(u,v)],
            color='black', ha='center', va='center', fontsize=8, fontweight=200
        )

    nx.draw_networkx_edges(graph, pos, edge_color=cmap(edge_weights), width=1.5, arrows=False)
    nx.draw_networkx_nodes(graph, pos, node_color=node_colors, node_size=300)
    nx.draw_networkx_labels(graph, pos, font_size=8)
    nx.draw_networkx_edge_labels(graph, pos, edge_labels=edge_labels)

    plt.title('Case ' + casefile.split('.')[0])
    color_bar = plt.colorbar(sm, ax=ax, label='P Power Flow')
    color_bar.set_ticks([])
    plt.legend(handles=[
        plt.Line2D([], [], marker='o', color='#fe98a7', label='REF'),
        plt.Line2D([], [], marker='o', color='#c3d7fc', label='PV'),
        plt.Line2D([], [], marker='o', color='#b0d097', label='PQ')
    ])
    plt.grid(True)
    plt.show()
