# Bioinformatics Graph Analysis Tool 🧬

## About the Project
This project is a Java-based bioinformatics application designed to parse, model, and analyze complex Protein-Protein Interaction (PPI) networks. By leveraging advanced Object-Oriented Programming (OOP) principles and custom Graph Data Structures (Adjacency Lists), the tool processes raw protein data and interaction links to reveal hidden biological connections.

## Key Features & Algorithms
* **Dynamic Graph Construction:** Reads large `.txt` datasets (`9606.protein.info` and `9606.protein.links`) and builds a directed/undirected graph based on a user-defined confidence score threshold.
* **Modified Dijkstra's Algorithm:** Finds the "Most Confident Path" between two proteins by prioritizing the shortest path (fewest edges) while maximizing the interaction confidence score.
* **Graph Traversal:** Implements standard Breadth-First Search (BFS) and Depth-First Search (DFS) for network exploration.
* **Network Metrics Calculation:**
  * **Average Degree:** Computes the average number of interactions per protein.
  * **Reciprocity:** Analyzes mutual interactions within the network.
  * **Exact Diameter:** Calculates the longest shortest-path across the entire graph using iterative BFS algorithms.

## Tech Stack
* **Language:** Java
* **Concepts:** Object-Oriented Programming (OOP), Data Structures (HashMaps, PriorityQueues, Stacks, Queues, LinkedLists), Algorithm Design.

## Usage
Upon running the application, a CLI (Command Line Interface) menu guides the user to:
1. Load the graph with a custom confidence threshold.
2. Search for specific protein annotations.
3. Check direct interactions between two proteins.
4. Discover the most confident path between targeted proteins.
5. Calculate comprehensive graph metrics.
6. Run BFS and DFS traversals from a specific origin node.
