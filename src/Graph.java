import java.io.BufferedReader;
import java.io.FileReader;
import java.io.IOException;
import java.util.*;

public class Graph implements GraphADT {
    // Adjacency list representation of the graph
    private Map<String, Vertex> vertices;
    private Map<String, List<Edge>> adjIndex;

    // In-memory database to store all parsed proteins
    private Map<String, Protein> proteinDatabase;

    public Graph() {
        this.vertices = new HashMap<>();
        this.adjIndex = new HashMap<>();
        this.proteinDatabase = new HashMap<>();
    }

    /**
     * Loads protein metadata into the in-memory database.
     */
    private void loadProteins(String infoFilePath) {
        System.out.println("Loading protein database...");
        try (BufferedReader br = new BufferedReader(new FileReader(infoFilePath))) {
            String line;
            boolean isFirstLine = true;
            while ((line = br.readLine()) != null) {
                if (isFirstLine) { isFirstLine = false; continue; }

                String[] parts = line.split("\t");
                if (parts.length >= 4) {
                    Protein p = new Protein(parts[0], parts[1], Integer.parseInt(parts[2]), parts[3]);
                    proteinDatabase.put(p.getId(), p);
                }
            }
        } catch (IOException | NumberFormatException e) {
            System.err.println("Error reading info file: " + e.getMessage());
        }
    }

    @Override
    public void loadGraph(String infoFilePath, String linksFilePath, double threshold) {
        if (proteinDatabase.isEmpty()) {
            loadProteins(infoFilePath);
        }

        System.out.println("Building graph with threshold: " + threshold + "...");

        // Reset graph structures for fresh loading
        vertices.clear();
        adjIndex.clear();

        try (BufferedReader br = new BufferedReader(new FileReader(linksFilePath))) {
            String line;
            br.readLine(); // Skip header

            while ((line = br.readLine()) != null) {
                String[] parts = line.split("\\s+");
                if (parts.length < 3) continue;

                double score = Double.parseDouble(parts[2]);
                // Normalize score to 0.0 - 1.0 range if necessary
                if (score > 1.0) score = score / 1000.0;

                if (score >= threshold) {
                    String id1 = parts[0];
                    String id2 = parts[1];

                    addVertexToGraph(id1);
                    addVertexToGraph(id2);

                    Vertex v1 = vertices.get(id1);
                    Vertex v2 = vertices.get(id2);

                    Edge newEdge = new Edge(v1, v2, score);
                    adjIndex.get(id1).add(newEdge);
                }
            }

            int totalEdges = adjIndex.values().stream().mapToInt(List::size).sum();
            System.out.println("Graph initialized successfully! Vertices: " + vertices.size() + ", Edges: " + totalEdges);

        } catch (IOException | NumberFormatException e) {
            System.err.println("Error reading links file: " + e.getMessage());
        }
    }

    private void addVertexToGraph(String id) {
        if (!vertices.containsKey(id)) {
            Protein p = proteinDatabase.getOrDefault(id, new Protein(id, id, 0, "Unknown"));
            Vertex v = new Vertex(p);
            vertices.put(id, v);
            adjIndex.put(id, new ArrayList<>());
        }
    }

    @Override
    public void searchProtein(String id) {
        if (vertices.containsKey(id)) {
            Protein p = vertices.get(id).getData();
            System.out.println("Protein: " + p.getPreferredName() + " (" + p.getId() + ")");
            System.out.println("Annotation: " + p.getAnnotation());
        } else {
            System.out.println("Vertex not found: " + id);
        }
    }

    @Override
    public void checkInteraction(String id1, String id2) {
        if (adjIndex.containsKey(id1)) {
            for (Edge edge : adjIndex.get(id1)) {
                if (edge.getDestination().getId().equals(id2)) {
                    System.out.println("Interaction FOUND! Confidence Score: " + edge.getWeight());
                    return;
                }
            }
        }
        System.out.println("No direct interaction found.");
    }

    private List<Edge> getOutgoingEdges(Vertex v) {
        return adjIndex.getOrDefault(v.getId(), Collections.emptyList());
    }

    /**
     * Finds the most confident path using a modified Dijkstra's Algorithm.
     * Prioritizes the shortest path (fewest edges) first, then maximizes the confidence score.
     */
    @Override
    public void findMostConfidentPath(String startId, String endId) {
        Vertex start = vertices.get(startId);
        Vertex end = vertices.get(endId);

        if (start == null || end == null) {
            System.out.println("Source or Destination protein not found in the graph.");
            return;
        }

        Map<Vertex, Double> minCosts = new HashMap<>();
        Map<Vertex, Vertex> prev = new HashMap<>();
        PriorityQueue<Entry> pq = new PriorityQueue<>(Comparator.comparingDouble(a -> a.score));

        for (Vertex v : vertices.values()) minCosts.put(v, Double.MAX_VALUE);
        minCosts.put(start, 0.0);
        pq.add(new Entry(start, 0.0));

        while (!pq.isEmpty()) {
            Entry current = pq.poll();
            Vertex u = current.v;

            if (current.score > minCosts.get(u)) continue;
            if (u.equals(end)) break;

            for (Edge edge : getOutgoingEdges(u)) {
                Vertex v = edge.getDestination();
                double weight = edge.getWeight();

                // Penalty of 1000 ensures path with fewest edges is chosen.
                // (1.0 - weight) acts as a tie-breaker for the highest confidence.
                double newCost = current.score + 1000.0 + (1.0 - weight);

                if (newCost < minCosts.get(v)) {
                    minCosts.put(v, newCost);
                    prev.put(v, u);
                    pq.add(new Entry(v, newCost));
                }
            }
        }

        if (minCosts.get(end) == Double.MAX_VALUE) {
            System.out.println("No path exists between " + startId + " and " + endId);
        } else {
            LinkedList<String> pathIds = new LinkedList<>();
            double totalSumScore = 0.0;
            Vertex curr = end;

            while (curr != null) {
                pathIds.addFirst(curr.getId());
                Vertex parent = prev.get(curr);

                if (parent != null) {
                    for (Edge e : getOutgoingEdges(parent)) {
                        if (e.getDestination().equals(curr)) {
                            totalSumScore += e.getWeight();
                            break;
                        }
                    }
                }
                curr = parent;
            }

            System.out.println("Most Confident Path:");
            System.out.printf("Total Cost = %.1f\n", totalSumScore * 1000.0);
            for (int i = 0; i < pathIds.size(); i++) {
                System.out.println((i + 1) + ". " + pathIds.get(i));
            }
        }
    }

    private static class Entry {
        Vertex v;
        double score;
        public Entry(Vertex v, double s) { this.v = v; this.score = s; }
    }

    @Override
    public void calculateMetrics() {
        int V = vertices.size();
        int E = adjIndex.values().stream().mapToInt(List::size).sum();

        System.out.println("Vertex Count: " + V);
        System.out.println("Edge Count: " + E);
        if (V > 0) System.out.printf("Average Degree: %.4f\n", (double)E/V);

        int totalRelations = 0;
        int mutualRelations = 0;
        Set<String> processedPairs = new HashSet<>();

        for (String uId : adjIndex.keySet()) {
            for (Edge e : adjIndex.get(uId)) {
                String vId = e.getDestination().getId();
                if (uId.equals(vId)) continue; // Ignore self-loops

                String pairKey = (uId.compareTo(vId) < 0) ? uId + "|" + vId : vId + "|" + uId;
                if (!processedPairs.add(pairKey)) continue;

                totalRelations++;

                // Check for reciprocity
                boolean isMutual = adjIndex.getOrDefault(vId, Collections.emptyList())
                        .stream()
                        .anyMatch(backEdge -> backEdge.getDestination().getId().equals(uId));

                if (isMutual) mutualRelations++;
            }
        }

        double reciprocity = (totalRelations == 0) ? 0.0 : (double) mutualRelations / totalRelations;
        System.out.printf("Reciprocity: %.4f\n", reciprocity);
        System.out.println("Calculating Exact Diameter (This may take a while)...");
        System.out.println("Diameter: " + calculateExactDiameter());
    }

    private int calculateExactDiameter() {
        int maxDist = 0;
        int count = 0;
        int total = vertices.size();

        for (Vertex startNode : vertices.values()) {
            count++;
            if (count % 1000 == 0) System.out.println("Analysis Progress: " + count + " / " + total);

            int localMax = 0;
            Queue<Vertex> q = new LinkedList<>();
            Map<Vertex, Integer> dist = new HashMap<>();

            q.add(startNode);
            dist.put(startNode, 0);

            while(!q.isEmpty()) {
                Vertex u = q.poll();
                int d = dist.get(u);
                if (d > localMax) localMax = d;

                for(Edge e : getOutgoingEdges(u)) {
                    Vertex v = e.getDestination();
                    if(!dist.containsKey(v)) {
                        dist.put(v, d + 1);
                        q.add(v);
                    }
                }
            }
            if (localMax > maxDist) maxDist = localMax;
        }
        return maxDist;
    }

    @Override
    public void bfs(String startId) {
        Vertex s = vertices.get(startId);
        if (s == null) { System.out.println("Vertex not found."); return; }

        Queue<Vertex> q = new LinkedList<>();
        Set<Vertex> visited = new HashSet<>();
        q.add(s); visited.add(s);

        System.out.print("BFS Traversal: ");
        int c = 0;
        while(!q.isEmpty()) {
            Vertex u = q.poll();
            System.out.print(u.getData().getPreferredName() + " -> ");
            if(++c > 50) { System.out.print("... (truncated)"); break; }

            for(Edge e : getOutgoingEdges(u)) {
                if(visited.add(e.getDestination())) {
                    q.add(e.getDestination());
                }
            }
        }
        System.out.println();
    }

    @Override
    public void dfs(String startId) {
        Vertex s = vertices.get(startId);
        if (s == null) { System.out.println("Vertex not found."); return; }

        Stack<Vertex> stack = new Stack<>();
        Set<Vertex> visited = new HashSet<>();
        stack.push(s);

        System.out.print("DFS Traversal: ");
        int c = 0;
        while(!stack.isEmpty()) {
            Vertex u = stack.pop();
            if(visited.add(u)) {
                System.out.print(u.getData().getPreferredName() + " -> ");
                if(++c > 50) { System.out.print("... (truncated)"); break; }

                for(Edge e : getOutgoingEdges(u)) {
                    if(!visited.contains(e.getDestination())) stack.push(e.getDestination());
                }
            }
        }
        System.out.println();
    }
}