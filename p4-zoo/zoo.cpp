// Project Identifier: 3E33912F8BAA7542FC4A1585D2DB6FE0312615B9
#include <getopt.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

using namespace std;

enum class Mode {
    NONE,
    MST,
    FASTTSP,
    OPTTSP
};

enum class Area {
    SAFE,
    WILD,
    WALL
};

struct Vertex {
    int x;
    int y;
    Area area;
};

struct MST {
    // how a vertex connects to the spanning tree
    vector<uint32_t> vertex_to_parent;
    double total_distance = 0.0;
};

struct Tour {
    vector<uint32_t> path;
    double total_distance = 0.0;
};

struct OptTSPState {
    const vector<Vertex> &vertices;
    vector<uint32_t> current_path;
    vector<uint32_t> best_path;
    double current_distance = 0.0;
    double best_distance = numeric_limits<double>::infinity();
};

double getSquaredDistance(const Vertex &a, const Vertex &b) {
    double dx = static_cast<double>(a.x) - b.x;
    double dy = static_cast<double>(a.y) - b.y;
    return dx * dx + dy * dy;
}

double getMSTDistance(const Vertex &a, const Vertex &b) {
    if ((a.area == Area::WILD && b.area == Area::SAFE) ||
        (a.area == Area::SAFE && b.area == Area::WILD)) {
        return numeric_limits<double>::infinity();
    }

    return getSquaredDistance(a, b);
}

double getDistance(const Vertex &a, const Vertex &b) {
    return sqrt(getSquaredDistance(a, b));
}

void setArea(Vertex &vertex) {
    if (vertex.x > 0 || vertex.y > 0) {
        vertex.area = Area::SAFE;
    } else if (vertex.x < 0 && vertex.y < 0) {
        vertex.area = Area::WILD;
    } else {
        vertex.area = Area::WALL;
    }
}

MST buildMST(const vector<Vertex> &vertices,
             vector<uint32_t> &&unvisited, // vertices that are not in spanning tree yet
             double (*distanceFunction)(const Vertex &, const Vertex &)) {
    size_t n = vertices.size();

    // smallest distance from vertex to a vertex that's in spanning tree
    vector<double> vertex_to_min_distance(n, numeric_limits<double>::infinity());
    
    MST mst;
    mst.vertex_to_parent.resize(n, 0);

    // start with the first unvisited vertex
    vertex_to_min_distance[unvisited[0]] = 0;

    while (!unvisited.empty()) {
        // find minimum distance for an unvisited vertex
        size_t min_index = unvisited.size();
        uint32_t min_vertex = 0;
        double min_distance = numeric_limits<double>::infinity();
        for (size_t i = 0; i < unvisited.size(); ++i) {
            if (vertex_to_min_distance[unvisited[i]] < min_distance) {
                min_index = i;
                min_vertex = unvisited[i];
                min_distance = vertex_to_min_distance[unvisited[i]];
            }
        }

        if (min_index == unvisited.size()) {
            mst.total_distance = numeric_limits<double>::infinity();
            return mst;
        }

        // add vertex with minimum distance to spanning tree
        unvisited[min_index] = unvisited.back();
        unvisited.pop_back();
        mst.total_distance += sqrt(min_distance);
        
        // update minimum distances
        for (uint32_t vertex : unvisited) {
            double distance = distanceFunction(vertices[min_vertex], vertices[vertex]);
            if (distance < vertex_to_min_distance[vertex]) {
                vertex_to_min_distance[vertex] = distance;
                mst.vertex_to_parent[vertex] = min_vertex;
            }
        }
    }

    return mst;
}

void runMST(const vector<Vertex> &vertices) {
    vector<uint32_t> unvisited(vertices.size());
    iota(unvisited.begin(), unvisited.end(), 0);
    auto mst = buildMST(vertices, std::move(unvisited), getMSTDistance);

    if (mst.total_distance == numeric_limits<double>::infinity()) {
        cerr << "Cannot construct MST\n";
        exit(1);
    }

    cout << mst.total_distance << "\n";
    for (size_t vertex = 1; vertex < vertices.size(); ++vertex) {
        size_t parent = mst.vertex_to_parent[vertex]; 
        cout << min(vertex, parent) << " " << max(vertex, parent) << "\n";
    }
}

Tour buildFastTour(const vector<Vertex> &vertices) {
    size_t n = vertices.size();
    
    Tour tour;
    tour.path.reserve(n);

    // start off tour with 0 -> 1 -> 0
    tour.path.emplace_back(0);
    tour.path.emplace_back(1);
    tour.total_distance = 2 * getDistance(vertices[0], vertices[1]);

    // add remaining vertices to tour one-by-one
    for (uint32_t j = 2; j < n; ++j) {
        // place the vertex in the position that results in smallest increase to tour distance
        double min_distance_change = numeric_limits<double>::infinity();
        size_t insert_after = 0;
        for (size_t i = 0; i < tour.path.size(); ++i) {
            size_t k = i + 1 < tour.path.size() ? i + 1 : 0;
            double distance_change = getDistance(vertices[tour.path[i]], vertices[j])
                                     + getDistance(vertices[j], vertices[tour.path[k]]) 
                                     - getDistance(vertices[tour.path[i]], vertices[tour.path[k]]);
            if (distance_change < min_distance_change) {
                min_distance_change = distance_change;
                insert_after = i;
            }
        }

        tour.path.insert(tour.path.begin() + static_cast<ptrdiff_t>(insert_after + 1), j);
        tour.total_distance += min_distance_change;
    }

    return tour;
}

void runFastTSP(const vector<Vertex> &vertices) {
    auto tour = buildFastTour(vertices);
    cout << tour.total_distance << "\n";
    for (uint32_t vertex : tour.path) {
        cout << vertex << " ";
    }
    cout << "\n";
}

bool isPromising(OptTSPState &state, size_t current_path_length) {
    if (state.current_distance > state.best_distance) {
        return false;
    }

    const auto &front = state.vertices[state.current_path.front()];
    const auto &back = state.vertices[state.current_path[current_path_length - 1]];
    double min_distance_to_front = numeric_limits<double>::infinity();
    double min_distance_from_back = numeric_limits<double>::infinity();
    for (size_t i = current_path_length; i < state.current_path.size(); ++i) {
        const auto &vertex = state.vertices[state.current_path[i]];
        double distance_to_front = getDistance(vertex, front);
        if (distance_to_front < min_distance_to_front) {
            min_distance_to_front = distance_to_front;
        }

        double distance_from_back = getDistance(back, vertex);
        if (distance_from_back < min_distance_from_back) {
            min_distance_from_back = distance_from_back;
        }
    }

    if (state.current_distance + min_distance_to_front + min_distance_from_back > state.best_distance) {
        return false;
    }

    vector<uint32_t> unvisited(state.current_path.begin() + static_cast<ptrdiff_t>(current_path_length),
                               state.current_path.end());
    auto mst = buildMST(state.vertices, std::move(unvisited), getSquaredDistance);

    return state.current_distance + min_distance_to_front + min_distance_from_back + mst.total_distance < state.best_distance;
}

void genPerms(OptTSPState &state, size_t current_path_length) {
    // base case
    if (current_path_length == state.current_path.size()) {
        double total_distance = state.current_distance 
                                + getDistance(state.vertices[state.current_path.back()], 
                                              state.vertices[state.current_path.front()]);
        if (total_distance < state.best_distance) {
            state.best_distance = total_distance;
            state.best_path = state.current_path; // copy
        }

        return;
    } 

    // stop early if path is not promising
    if (!isPromising(state, current_path_length)) {
        return;
    }

    // recursive case
    for (size_t i = current_path_length; i < state.current_path.size(); ++i) {
        // extend path
        swap(state.current_path[current_path_length], state.current_path[i]);
        double distance = getDistance(state.vertices[state.current_path[current_path_length - 1]],
                                      state.vertices[state.current_path[current_path_length]]);
        state.current_distance += distance;

        // recurse
        genPerms(state, current_path_length + 1);

        // backtrack
        swap(state.current_path[current_path_length], state.current_path[i]);
        state.current_distance -= distance;
    }
}

void runOptTSP(const vector<Vertex> &vertices) {
    // seed with fast tour
    auto tour = buildFastTour(vertices);

    OptTSPState state{vertices, {}, {}};
    state.current_path.resize(vertices.size());
    iota(state.current_path.begin(), state.current_path.end(), 0);
    state.best_path = std::move(tour.path);
    state.best_distance = tour.total_distance;

    genPerms(state, 1);

    cout << state.best_distance << "\n";
    for (uint32_t vertex : state.best_path) {
        cout << vertex << " ";
    }
    cout << "\n";
}

int main(int argc, char *argv[]) {
    ios_base::sync_with_stdio(false);
    cout << setprecision(2) << fixed;

    static option longOpts[] = {
        {"help", no_argument, nullptr, 'h'},
        {"mode", required_argument, nullptr, 'm'},
        {nullptr, 0, nullptr, 0}
    };

    Mode mode = Mode::NONE;
    int choice = 0;
    while ((choice = getopt_long(argc, argv, "hm:", longOpts, nullptr)) != -1) {
        switch (choice) {
        case 'h':
            cout << "Usage: " << argv[0] << " -m {MST|FASTTSP|OPTTSP}\n";
            exit(0);
        case 'm': {
            string arg = optarg;
            if (arg == "MST") mode = Mode::MST;
            else if (arg == "FASTTSP") mode = Mode::FASTTSP;
            else if (arg == "OPTTSP") mode = Mode::OPTTSP;
            break;
        }
        default:
            cerr << "Unknown option\n";
            exit(1);
        }
    }

    if (mode == Mode::NONE) {
        cerr << "Error: invalid mode\n";
        exit(1);
    }

    size_t n;
    cin >> n;

    vector<Vertex> vertices(n);
    for (auto &vertex : vertices) {
        cin >> vertex.x >> vertex.y;
        setArea(vertex);
    }
    
    switch (mode) {
    case Mode::MST:
        runMST(vertices);
        break;
    case Mode::FASTTSP:
        runFastTSP(vertices);
        break;
    case Mode::OPTTSP:
        runOptTSP(vertices);
        break;
    default:
        break;
    }
    
    return 0;
}