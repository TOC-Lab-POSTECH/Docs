# Maximum Numerical Discrepancy

This document describes **Maximum Numerical Discrepancy** implemented in this repository. Given a set of points in $$[0,\Delta]^2$$, the task is to find the axis-aligned rectangle whose point count differs most from the count expected under a uniform distribution.

The C++17 implementation compares an **exact algorithm**, an **ε-sampling approximation**, and a **Range Counting Oracle (RCO) approximation** on the same input. The RCO algorithm builds a compact summary of rectangle counts and searches that summary for a high-discrepancy rectangle.

***

### Maximum Numerical Discrepancy (Conceptual Overview)

#### Definition

Let $$P$$ be a set of $$n$$ points in $$[0,\Delta]^2$$. For an axis-aligned rectangle $$R$$ inside the rectangle, define

* $$C(R) = |P \cap R|$$, the number of points in the rectangle.
* $$E(R) = n \frac{\mathrm{area}(R)}{\Delta^2}$$, the expected count under a uniform distribution.

The **numerical discrepancy** of the rectangle is the absolute difference between these counts. The **maximum numerical discrepancy** is the largest such difference over all admissible rectangles.

* $$D(R) = \left|C(R)-E(R)\right|$$
* $$D^{*}(P) = \max_{R} D(R)$$

For example, a rectangle covering one quarter of the domain has an expected count of 25 among 100 points. A count of 40 and a count of 10 both give a discrepancy of 15. The first rectangle has an **excess** of points and the second has a **deficit**.

The exact solver examines both cases. It includes boundary points when maximizing the excess and counts only interior points when maximizing the deficit. The benchmark reports discrepancy in point-count units. Dividing by $$n$$ gives the normalized discrepancy.

The **exact algorithm** runs in $$O(n^2 \log^2 n)$$ time. It sweeps over candidate bottom and top edges and uses dynamic convex hulls to choose the left and right edges. There are $$O(n^2)$$ sweep events, each taking at most $$O(\log^2 n)$$ time. [Exact solver implementation](https://github.com/TOC-Lab-POSTECH/Max-MND/blob/06d440ba9b5459dbfbb9b134544a054ebd7abb9c/class/source/exact_alg.cpp#L500-L599)

> D. P. Dobkin, D. Gunopulos, and W. Maass, [*Computing the Maximum Bichromatic Discrepancy, with Applications to Computer Graphics and Machine Learning*](https://igi-web.tugraz.at/PDF/74.pdf#page=13), Journal of Computer and System Sciences 52 (1996), 453–470. Theorem 7 covers numerical discrepancy for axis-aligned rectangles.

***

#### Sublinear Algorithm in Range Counting Oracle

A **Range Counting Oracle** returns the number of points in a query rectangle. Once the count of a region is known, a single query for its left half also determines the count of its right half by subtraction.

* **Partition the domain.** Divide the square into a grid and query its horizontal strips.
* **Compress the counts.** Split the grid recursively along the x-axis. Merge neighboring y-intervals with small combined counts and stop splitting regions that contain few points.
* **Search the summary.** For a candidate rectangle, fully contained bins give a lower bound on its point count. Intersecting bins and the counts of unresolved regions give an upper bound. The search uses both bounds to detect excesses and deficits.

For a fixed $$\varepsilon$$, the number of oracle queries has an upper bound independent of $$n$$. The search itself makes **no further oracle queries**. This is the sense in which the algorithm is sublinear when a range-counting oracle is already available. [Compression and search](https://github.com/TOC-Lab-POSTECH/Max-MND/blob/06d440ba9b5459dbfbb9b134544a054ebd7abb9c/class/source/approx_alg.cpp#L158-L354)

***

### Repository

{% embed url="https://github.com/TOC-Lab-POSTECH/Max-MND" %}

***

### Class Synopsis

```cpp
// Public declarations from class/header/approx_alg.h
class RangeTree;

namespace mnd {

struct ApproxResult;

class CompressedXTree {
public:
    CompressedXTree(const RangeTree& oracle, int n, int delta, double epsilon);
    ApproxResult find_best_grid_rectangle() const;
};

ApproxResult approximate_mnd(const RangeTree& oracle, int n,
                             int delta, double epsilon);

} // namespace mnd
```

The constructor of `mnd::CompressedXTree` queries the oracle and stores a hierarchy of x-intervals and their compressed y-bins. The method `find_best_grid_rectangle()` returns the grid rectangle with the largest discrepancy lower bound. The convenience function `mnd::approximate_mnd()` performs both steps in one call. [Public interface](https://github.com/TOC-Lab-POSTECH/Max-MND/blob/06d440ba9b5459dbfbb9b134544a054ebd7abb9c/class/header/approx_alg.h)

***

### Dependencies

#### STL

* `<vector>` and `<memory>` store points, tree nodes, and bin counts.
* `<algorithm>` and `<iterator>` support sorting, merging, and binary search.
* `<cmath>`, `<cstdint>`, and `<limits>` support threshold calculations and integer score arithmetic.
* `<random>` and `<chrono>` support reproducible trials and timing measurements.

#### Library

* `"point.h"` defines the input point type.
* `"RCO.h"` provides the range tree for rectangle-count queries.
* `"approx_alg.h"` defines the compressed tree, grid rectangles, and RCO results.
* `"exact_alg.h"` and `"sampling.h"` provide the exact and ε-sampling algorithms.
* `"experiment.h"` runs the selected methods on a shared input and compares their scores.

The headers are in `class/header` and the implementations are in `class/source`. The project uses C++17 and the standard library. The command-line runner also uses floating-point `std::from_chars` from `<charconv>`.

***

### Design Notes

* **Shared input**
  * The benchmark uses unit-weight points with integer coordinates from 1 through $$\Delta$$. The x-coordinates are pairwise distinct, as are the y-coordinates, so $$1 \le n \le \Delta$$.
  * All selected algorithms use the same points within a trial. The runner computes the exact baseline once per trial and reuses it across ε values.
* **Sampling baseline**
  * The ε-sampling method draws a uniform sample and uses its coordinate quantiles to form a grid of candidate boundaries. The benchmark evaluates the selected rectangle on the full point set. [Sampling implementation](https://github.com/TOC-Lab-POSTECH/Max-MND/blob/06d440ba9b5459dbfbb9b134544a054ebd7abb9c/class/source/sampling.cpp)
* **RCO grid resolution and boundaries**
  * For $$0 < \varepsilon \le 1$$, the RCO algorithm uses $$M$$ cells per axis, where $$M$$ is the smallest power of two at least $$8/\varepsilon$$. The tree has height $$h=\log_2 M$$.
  * An index interval $$[a,b)$$ corresponds to the geometric interval $$(a\Delta/M,b\Delta/M]$$. The method `integer_bounds()` converts both axes to inclusive integer bounds for the oracle.
* **Compression threshold**
  * The cutoff is $$t=\left\lfloor\frac{\varepsilon n}{8(h+1)}\right\rfloor$$. A node with at most $$t$$ points stores its count and stops splitting. At other nodes, adjacent y-bins can merge if their combined count is at most $$t$$.
* **Discrepancy lower bound**
  * Suppose the summary gives $$L(R) \le C(R) \le U(R)$$. Even the smallest plausible count may exceed the expectation, or the largest plausible count may fall below it.
  * The score used for search is $$B(R)=\max\{0,L(R)-E(R),E(R)-U(R)\}$$. It satisfies $$B(R) \le D(R)$$. The runner recounts the returned rectangle on the original input to report its actual discrepancy.
* **Query cost**
  * The root needs at most $$M$$ strip queries. Each of at most $$M-1$$ internal nodes makes at most $$M$$ queries, one per parent bin. This gives a simple upper bound of $$M^2$$ queries, or $$O(1/\varepsilon^2)$$. Merging bins and pruning light nodes can reduce the count.
  * A tighter bound follows from the merge rule. Pair adjacent bins at each node. Each pair accounts for at least $$t+1$$ points, and each node with bins also has at least $$t+1$$ points. Since nodes at the same depth cover disjoint x-intervals, a level stores $$O(n/(t+1))$$ bins in total. Substituting the cutoff and summing over the levels gives $$O(\varepsilon^{-1}\log^2(2/\varepsilon))$$ oracle queries.
  * Constructing the repository's `RangeTree` costs $$O(n\log n)$$ time and space. One rectangle query costs $$O(\log^2 n)$$ time. The benchmark measures construction separately and spends up to $$O(n)$$ time on the final recount. [Range tree](https://github.com/TOC-Lab-POSTECH/Max-MND/blob/06d440ba9b5459dbfbb9b134544a054ebd7abb9c/class/source/RCO.cpp) · [Benchmark evaluation](https://github.com/TOC-Lab-POSTECH/Max-MND/blob/06d440ba9b5459dbfbb9b134544a054ebd7abb9c/class/source/experiment.cpp#L84-L113)

***

### Overall Structure

{% tabs %}
{% tab title="Data Structures" %}

<table><thead><tr><th width="140">Name</th><th width="220">Type</th><th>Description</th></tr></thead><tbody><tr><td><code>Point</code></td><td><code>struct</code></td><td>Integer coordinates <code>x</code> and <code>y</code> and weight <code>w</code>. The shared benchmark uses unit weights.</td></tr><tr><td><code>RangeTreeNode</code></td><td><code>struct</code></td><td>An x-interval, the sorted y-coordinates of its points, and links to its two children.</td></tr><tr><td><code>XNode</code></td><td>Private <code>struct</code> in <code>mnd::CompressedXTree</code></td><td>Stores the point count, the first child index, and the compressed y-bins of an x-interval.</td></tr><tr><td><code>YBin</code></td><td>Private <code>struct</code> in <code>mnd::CompressedXTree</code></td><td>A consecutive range of grid rows and the number of points it contains in the current x-interval.</td></tr><tr><td><code>mnd::GridRectangle</code></td><td><code>struct</code></td><td>The half-open index ranges <code>[x_begin, x_end)</code> and <code>[y_begin, y_end)</code>.</td></tr><tr><td><code>mnd::GridIntegerBounds</code></td><td><code>struct</code></td><td>Inclusive coordinate limits for a count query. A rectangle can have positive area and contain no lattice points.</td></tr><tr><td><code>mnd::ApproxResult</code></td><td><code>struct</code></td><td>The selected rectangle, grid size, domain size, scaled lower bound, and number of construction queries.</td></tr></tbody></table>
{% endtab %}

{% tab title="Class" %}

<table><thead><tr><th width="220">Name</th><th width="170">Role</th><th>Description</th></tr></thead><tbody><tr><td><code>RangeTree</code></td><td>Counting oracle</td><td>Answers inclusive rectangle-count queries by searching sorted y-lists in the x-tree.</td></tr><tr><td><code>mnd::CompressedXTree</code></td><td>Compression and search</td><td>Queries the oracle during construction and searches the stored summary for a rectangle.</td></tr><tr><td><code>PrefixMaximumTree</code></td><td>Internal search helper</td><td>Maintains scores for candidate bottom edges as the top edge moves up the grid.</td></tr><tr><td><code>mnd::ExperimentTrial</code></td><td>Benchmark driver</td><td>Runs the selected methods on one input and caches the exact result across ε values.</td></tr></tbody></table>
{% endtab %}

{% tab title="Functions" %}

<table><thead><tr><th width="420">Name</th><th width="180">Input</th><th>Output</th></tr></thead><tbody><tr><td><code>RangeTree::range_count(x1, x2, y1, y2)</code></td><td>Inclusive x- and y-bounds</td><td>Number of points in the query rectangle.</td></tr><tr><td><code>mnd::CompressedXTree(oracle, n, delta, epsilon)</code></td><td>An oracle, the point count, the side length, and ε</td><td>A compressed tree ready for search.</td></tr><tr><td><code>CompressedXTree::find_best_grid_rectangle()</code></td><td>The constructed tree</td><td>An <code>mnd::ApproxResult</code> maximizing the lower bound. Ties favor the lexicographically smallest index tuple.</td></tr><tr><td><code>mnd::approximate_mnd(oracle, n, delta, epsilon)</code></td><td>The same four constructor arguments</td><td>An <code>mnd::ApproxResult</code> from one construction and search.</td></tr><tr><td><code>ApproxResult::integer_bounds()</code></td><td>The selected grid rectangle</td><td>Inclusive integer bounds. Check <code>empty()</code> before querying.</td></tr><tr><td><code>ApproxResult::discrepancy_lower_bound()</code></td><td>The stored score and grid size</td><td>A lower bound on the discrepancy in point-count units.</td></tr><tr><td><code>exact_alg::maximum_numerical_discrepancy(points, delta)</code></td><td>Points and domain side length</td><td>An <code>exact_alg::Result</code> with the best excess and deficit rectangles.</td></tr><tr><td><code>grid_mnd::approximate(points, delta, epsilon, failure_probability, rng)</code></td><td>Points, domain, approximation parameters, and random generator</td><td>A <code>grid_mnd::Result</code> with the selected rectangle and its estimated and measured discrepancy.</td></tr><tr><td><code>mnd::ExperimentTrial::run(epsilon)</code></td><td>One ε value</td><td>A <code>mnd::SelectedExperimentResult</code> with scores and timings for the selected methods.</td></tr></tbody></table>
{% endtab %}
{% endtabs %}

***

### Example Usage

The following example builds a range tree for four points, searches the compressed tree, and checks the returned rectangle with one additional range-count query.

```cpp
#include "RCO.h"
#include "approx_alg.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

int main() {
    const std::vector<Point> points{{1, 1}, {2, 2}, {3, 3}, {8, 8}};
    const int n = static_cast<int>(points.size());
    const int delta = 8;
    const double epsilon = 0.5;

    const RangeTree oracle(points);
    const mnd::CompressedXTree tree(oracle, n, delta, epsilon);
    const auto result = tree.find_best_grid_rectangle();

    const auto bounds = result.integer_bounds();
    int count = 0;
    if (!bounds.empty()) {
        count = oracle.range_count(bounds.x_min, bounds.x_max,
                                   bounds.y_min, bounds.y_max);
    }
    const long double expected = n * result.area_fraction();

    std::cout << std::fixed << std::setprecision(6)
              << "Construction queries: " << result.oracle_queries << '\n'
              << "Lower bound: " << result.discrepancy_lower_bound() << '\n'
              << "Discrepancy: " << std::abs(count - expected) << '\n';
}
```

Save the example as `example.cpp` in the repository root. Compile and run it with a C++17 compiler.

```bash
g++ -std=c++17 -O2 -I class/header example.cpp \
    class/source/RCO.cpp class/source/approx_alg.cpp -o example
./example
```

```text
Construction queries: 27
Lower bound: 2.609375
Discrepancy: 2.609375
```

The selected rectangle is $$(0.5,3] \times (0.5,3]$$. It contains three points and has an expected count of $$4(2.5/8)^2=0.390625$$. Its discrepancy is therefore $$3-0.390625=2.609375$$. In this example the lower bound equals the measured discrepancy. The final verification query is separate from the 27 construction queries.

The exact solver finds the closed rectangle $$[1,3] \times [1,3]$$. It contains the same three points in a smaller area, giving a discrepancy of $$3-4(2/8)^2=2.75$$. The gap between the exact and RCO scores is $$0.140625$$.
