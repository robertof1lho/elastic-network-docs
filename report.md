# Analysis of Disordered Elastic Network Optimizations  

## Introduction

I analyzed **270 optimization runs** of disordered elastic networks, combining **9 different network microstructures**, **3 distance layouts** (`Small`, `Medium`, `Large`), and **10 protected-area patterns**. For each run, we evaluated the **final fitness function value** (`Final FF`) and the **number of pruning steps** (`Last Step`, i.e., the number of bonds removed), together with the optimization stopping reason.

At a global level, errors tend to cluster around `Final FF ≈ 0.5` with **moderate pruning cost**. Dense, well-connected networks with intermediate or large source–target distances usually perform better, whereas strongly stressed or heavily protected configurations are harder to optimize.

The main objective is to understand **how much control we have over the mechanical response** of such networks by tuning three design axes:

- **Microstructure** (`Network`),
- **Distance layout** (`Distance` category),
- **Protected-area pattern** (`Protected Area`).

The goals of this analysis are:

1. **Quantify** how `Network`, `Distance`, and `Protected Area` affect:
   - the final error (`Final FF`), and  
   - the pruning cost (`Last Step`).

2. **Visualize clusters and patterns** using:
   - scatter plots of **`Final FF` vs `Last Step`** by network and distance,  
   - **heatmaps** of mean `Final FF` across `Network × Distance` and `Protected Area × (Network/Distance)`.

3. **Physically interpret** the observed trends in terms of density, disorder, residual stress, damping, and the degrees of freedom available for bond pruning.

---

## 1. Context and Objectives

### Networks

Each network corresponds to a different microscopic configuration or simulation parameter regime:

- **`net_mix_balanced_slowcool`**  
  Balanced mixture of radii 1.2–1.8, equal populations, slow quench.  
  → Baseline case for stability and convergence.

- **`net_mix_balanced_fastcool`**  
  Same composition as above, but fast quench.  
  → Higher residual stress, metastable configurations.

- **`net_small_dominated`**  
  160 small atoms vs. 40 large atoms.  
  → High-density regions, many short-range contacts and redundant load paths.

- **`net_large_dominated`**  
  40 small atoms vs. 160 large atoms (inverse of `net_small_dominated`).  
  → Sparser network, longer-range connectivity.

- **`net_polydisperse_wide`**  
  Radii 1.0–1.9 with broad size distribution.  
  → High structural disorder and heterogeneous stress distribution.

- **`net_midband_dominated`**  
  Dominated by mid-sized atoms (60–140–140–60 distribution).  
  → Intermediate density, several mechanically equivalent load paths.

- **`net_soft_contacts`**  
  Same base geometry as one of the mixed networks, but with reduced normal stiffness (`Kn = 0.5`).  
  → Softer contacts, smoother deformations; tests stability in shallower energy landscapes where bonds are more compliant.

- **`net_low_damp_relax`**  
  Lower damping (`p_damp = 0.4`, `iso_p = 0.2`).  
  → More oscillatory relaxation and slower convergence to mechanical equilibrium.

- **`net_1`**  
  Generic baseline network.
  
---

### Final Fitness Function (Final FF)

At the end of each optimization, the fitness function is computed as the normalized mismatch between the **strain ratio** measured on the source bead pair and the target bead pair and a prescribed target ratio. The metric used is:

    fitness = ((current_ratio / TARGET_RATIO) - 1.0)^2

where:
- current_ratio = strain_source / strain_target (after relaxation)
- TARGET_RATIO = 5.0 (we want the source pair to experience five times the strain of the target pair)

Lower `Final FF` values indicate better mechanical performance: the closer `Final FF` is to zero, the closer the network is to the prescribed mechanical behavior. Each reported `Final FF` corresponds to the **last optimization step** (last recorded iteration), after which the algorithm stopped due to either a convergence criterion or lack of further improvement.

---

### Protected Areas (Protected Regions for Bonds)

During the iterative bond-pruning process, a **protected region** can be defined in the network: a subset of space where bonds are not allowed to be removed. Bonds whose endpoints or midpoints lie inside this region are flagged with `protected = 1` and are excluded from pruning.

Ten types of protected areas are implemented (including the control case with no protection):

- **`control`** – No protected area (baseline case, no spatial constraints on pruning).  
- **`back_source`** – Hollow semi-circular region behind the source beads (opposite to the direction of the target), defined between inner and outer radii so that a small area around the source itself remains unprotected.  
- **`back_target`** – Hollow semi-circular region behind the target beads (opposite to the direction of the source), analogous to back_source but centered at the target.
- **`dispersed_small`** – Multiple small circular protected regions arranged in a hexagonal-like pattern across the domain (each circle with diameter ≈ 3.4 and spacing ≈ 5.2 units).  
- **`dispersed_big`** – Larger circular protected regions in an alternating pattern (each with diameter ≈ 5.5 and spacing ≈ 7.0 units).  
- **`big_center`** – One large circular protected region centered in the box (radius ≈ 4.5).  
- **`small_center`** – One small circular protected region at the box center (radius ≈ 2.5).  
- **`border`** – A protected frame along the box boundaries (thickness ≈ 2.5 units), forming a perimeter ring of non-removable bonds.  
- **`horizontal_line`** – A protected horizontal band across the middle of the box (thickness ≈ 2.5 units).  
- **`vertical_line`** – A protected vertical band across the center of the box (thickness ≈ 2.5 units).

All these geometries are implemented with full support for periodic boundary conditions and are generated automatically by the function `define_protected_areas()` in `auto_optimize.py`.

The presence (or absence) of protected areas allows us to assess how spatial constraints on bond removal influence optimization outcomes. In the following sections, we detail the behavior of each network and discuss the results in terms of `Final FF`, identifying which combinations of distance layout and protected area yield the best performance and proposing physical hypotheses for these trends.

---

## 2. Data and Methodology

### 2.1 Dataset Structure

After cleaning header rows and auxiliary columns, the final dataset contains:

- **270 runs** = 9 networks × 3 distances × 10 protected areas.  
- Columns used in the analysis:
  - `Network` ∈ {`net_1`, `net_low_damp_relax`, `net_midband_dominated`, `net_mix_balanced_fastcool`, `net_mix_balanced_slowcool`, `net_polydisperse_wide`, ...}
  - `Distance` ∈ {`Small`, `Medium`, `Large`}
  - `Protected Area` ∈ 10 categories:
    - `Back Source`, `Back Target`, `Big Center`, `Border`, `Control`,  
      `Disperced Big`, `Disperced Small`, `Horizontal Line`, `Small Center`, `Vertical Line`
  - `Final FF` (lower is better; 0 means perfect match to target)
  - `Last Step` (number of pruning steps / bonds pruned)
  - `Reason Stop` ∈ {`NO_IMPROVEMENT_ON_FF`, `NO_PRUNING_ALL_PROTECTED`}

### 2.2 Global Statistics

Global summary:

- Number of runs: **270**
- `Final FF`:
  - Mean ≈ **0.5122**
  - Std ≈ **0.2323**
  - Min ≈ **0.1674**
  - Max ≈ **0.9995**
- `Last Step`:
  - Mean ≈ **107.9**
  - Std ≈ **63.7**
  - Min = **11**
  - Max = **343**
- Pearson correlation between `Final FF` and `Last Step` ≈ **−0.27**
  → On average, more pruning tends to reduce the final error, but with substantial scatter.

---

## 3. Results

### 3.1 Comparison by Network

Mean `Final FF` and `Last Step` per network:

| Network                     | Final FF (mean) | Last Step (mean) |
|-----------------------------|-----------------|------------------|
| `net_small_dominated`       | **0.3984**      | 97.4             |
| `net_midband_dominated`     | 0.4397          | **142.7**        |
| `net_low_damp_relax`        | 0.4723          | 111.4            |
| `net_mix_balanced_slowcool` | 0.4933          | 124.0            |
| `net_1`                     | 0.5504          | 85.6             |
| `net_polydisperse_wide`     | 0.5879          | 101.2            |
| `net_mix_balanced_fastcool` | **0.6718**      | 86.0             |
| `net_large_dominated`       | 0.4740          | 100.2            |
| `net_soft_contacts`         | 0.5227          | 122.7            |

**Key observations:**

- **Best overall average:**  
  `net_small_dominated` achieves the lowest mean `Final FF` (~0.40) with **moderate pruning effort** (~97 steps).  
  This aligns with its **high-density microstructure** (many small atoms and redundant load paths).

- **Good but pruning-expensive:**  
  `net_midband_dominated` and `net_mix_balanced_slowcool` reach reasonably low errors (≈ 0.44–0.49) but require **high pruning effort** (≈ 143 and 124 steps, respectively).  
  Physically, these networks are relatively stable and require substantial restructuring to enforce the desired mechanical behavior.

- **`net_large_dominated` as a sparse counterpart:**  
  Although its mean `Final FF` (~0.47) is not as good as `net_small_dominated`, it still reaches **very low errors in the best cases**, especially for `Large` distances (see Section 3.3).  
  This shows that even a relatively sparse network can be strongly optimized, but the solution is more sensitive to which bonds remain prunable (i.e., more dependent on protected-area placement).

- **`net_soft_contacts` underperform slightly despite more pruning:**  
  With mean `Final FF` ≈ 0.52 and a relatively high mean `Last Step` (~123), the soft-contact network deforms readily but struggles to create a **strong strain contrast** between source and target.  
  In other words, pruning has to work against a globally compliant medium, and even removing many bonds tends to distribute deformation more evenly.

- **Worst overall average:**  
  `net_mix_balanced_fastcool` exhibits the **highest mean error** (≈ 0.67) despite a pruning cost similar to `net_1`.  
  This is consistent with strong **residual stress** and metastability created by fast quenching: pruning does not reorganize the network smoothly.

- **Disordered benchmark:**  
  `net_polydisperse_wide` sits in a **mid-to-bad** region: high disorder makes pruning outcomes highly configuration-dependent, often requiring many steps for modest error reduction.

![Figure 1 – Final FF vs Last Step colored by Network](assets/fig1_ff_vs_steps_by_network.png)

In **Figure 1** (scatter plot of `Final FF` vs `Last Step`, colored by `Network`), each network forms a characteristic cluster in the error–cost space, with `net_small_dominated` occupying the “good FF / moderate cost” region and `net_mix_balanced_fastcool` dominating the high-error region.

---

### 3.2 Effect of Distance Layout (Small, Medium, Large)

Mean `Final FF` and `Last Step` by `Distance`:

| Distance | Final FF (mean) | Last Step (mean) |
|----------|------------------|------------------|
| `Large`  |   0.4694         | **123.5**        |
| `Medium` |   0.4637         |   111.4          |
| `Small`  | **0.6036**       | **88.8**         |

**Interpretation:**

- Both **`Medium` and `Large`** distance layouts achieve **lower errors** than `Small`.  
- **`Large`** is the most pruning-intensive (≈ 120 steps), followed by `Medium` (≈ 111 steps).  
- **`Small`** is the “cheap pruning” layout: it tends to require fewer steps but results in **significantly higher errors**.

![Figure 2 – Final FF vs Last Step colored by Distance](assets/fig2_ff_vs_steps_by_distance.png)

In **Figure 2** (`Final FF` vs `Last Step` colored by `Distance`):

- Points with `Small` distance cluster at **higher FF**, even with fewer steps.  
- `Medium` produces several **low-FF points** at higher pruning levels.  
- `Large` sits in an intermediate band of pruning cost with reasonably low FF.

---

### 3.3 Network × Distance Interactions

Mean `Final FF` by `Network × Distance` (core of the heatmap in **Figure 3**):

| Network                     | Large   | Medium   | Small   |
|-----------------------------|---------|----------|---------|
| `net_1`                     | 0.5058  | 0.4922   | 0.6533  |
| `net_large_dominated`       | **0.3174** | 0.4664   | 0.6384  |
| `net_low_damp_relax`        | 0.3370  | 0.4094   | 0.6706  |
| `net_midband_dominated`     | 0.5820  | **0.3119** | 0.4253  |
| `net_mix_balanced_fastcool` | 0.4986  | **0.9894** | 0.5273  |
| `net_mix_balanced_slowcool` | 0.4195  | 0.4421   | 0.6182  |
| `net_polydisperse_wide`     | 0.5575  | 0.5378   | 0.6683  |
| `net_small_dominated`       | 0.5225  | **0.1942** | 0.4783  |
| `net_soft_contacts`         | 0.4844  | **0.3306** | 0.7531  |

![Figure 3 – Heatmap of mean Final FF by Network × Distance](assets/fig3_heatmap_network_distance.png)

**Highlighted combinations:**

- **`net_small_dominated` + `Medium` distance**  
  - Mean `Final FF` ≈ **0.19** (by far the best combination).  
  - Most runs in this group achieve `Final FF` between **0.17 and 0.21**, with one outlier around **0.40** when a less favorable protected area is used. The number of steps ranges roughly from **97 to 142**.  
  → Dense microstructure + intermediate distances provide **ideal conditions** for the pruning algorithm to tune the source–target strain ratio.

- **`net_large_dominated` + `Large` distance**  
  - Mean `Final FF` ≈ **0.31** with a relatively high number of steps.  
  - Here, long-range source–target separation in a **sparse backbone** is still made highly anisotropic by pruning, but the solution is more “fragile”: if critical bonds fall inside protected areas, performance degrades quickly.  
  → This combination is a good example of how a thin but well-pruned structure can behave mechanically as desired.

- **`net_soft_contacts` + `Medium` distance**  
  - Mean `Final FF` ≈ **0.33**, clearly better than its `Small` layout (~0.75).  
  - At medium distances, pruning can create a directional compliance channel even in a soft material, especially when combined with favorable protected areas (e.g., `Disperced Small`).  
  → This shows that even in very compliant networks, geometry and protection can “focus” the deformation where needed.

- **`net_low_damp_relax` + `Large`**  
  - Mean `Final FF` ≈ **0.34** with `Last Step` ≈ 160.  
  → Low damping (oscillatory relaxation) plus long-range connectivity require extensive pruning but still converge well.

- **`net_midband_dominated` + `Medium`**  
  - Mean `Final FF` ≈ **0.31**, steps still high (~126).  
  → There are many mechanically equivalent paths; the algorithm must prune heavily to select a preferred path.

- **`net_mix_balanced_fastcool` + `Medium`**  
  - Mean `Final FF` ≈ **0.99**, essentially worst-case behavior.  
  → High residual stress + medium distances and specific protection patterns severely hinder effective pruning.

---

### 3.4 Effect of Protected Area

Mean `Final FF` and `Last Step` by `Protected Area`:

| Protected Area   | Final FF (mean) | Last Step (mean) |
|------------------|------------------|------------------|
| `Small Center`   | **0.4244**       | 122.0            |
| `Back Source`    | 0.4264           | 107.7            |
| `Control`        | 0.4338           | 112.9            |
| `Border`         | 0.4954           | **80.2**         |
| `Back Target`    | 0.4882           | 109.2            |
| `Horizontal Line`| 0.4997           | 129.5            |
| `Big Center`     | 0.5022           | 120.2            |
| `Disperced Small`| 0.5279           | 134.4            |
| `Vertical Line`  | 0.5585           | 112.9            |
| `Disperced Big`  | **0.7658**       | **49.7**         |

![Figure 4 – Mean Final FF by Protected Area](assets/fig4_ff_by_protection.png)

![Figure 5 – Stop reasons vs Protected Area](assets/fig5_stop_reason_by_protection.png)

**Interpretation:**

- **Best-performing protected areas** (low `Final FF`):
  - `Small Center`, `Back Source`, and `Control`.  
  - These patterns preserve structurally important regions **without freezing too many critical bonds**, leaving sufficient flexibility for pruning.

- **Worst-performing protected area:**  
  - `Disperced Big` shows:
    - Very high mean `Final FF` (~0.76),
    - Very low mean `Last Step` (~49).  
  → This strongly suggests that **many important load-carrying bonds are protected and cannot be pruned**, so the algorithm has little leverage to change the mechanical behavior.

Looking at the cross-tabulation between `Protected Area` and `Reason Stop`:

| Protected Area   | NO_IMPROVEMENT_ON_FF | NO_PRUNING_ALL_PROTECTED |
|------------------|----------------------|--------------------------|
| `Control`        | **27**               | 0                        |
| `Small Center`   | 26                   | 1                        |
| `Back Source`    | 25                   | 2                        |
| `Back Target`    | 16                   | 11                       |
| `Big Center`     | 14                   | 13                       |
| `Border`         | 6                    | 21                       |
| `Disperced Big`  | **2**                | **25**                   |
| `Disperced Small`| 13                   | 14                       |
| `Horizontal Line`| 12                   | 15                       |
| `Vertical Line`  | 13                   | 14                       |

- For `Control`, the algorithm **always** stops due to `NO_IMPROVEMENT_ON_FF`, indicating that pruning is not blocked by protection constraints.
- For `Disperced Big` and `Border`, the algorithm **frequently stops** with `NO_PRUNING_ALL_PROTECTED`, and `Final FF` remains close to 1.  
  → These patterns almost “lock” the network, making meaningful pruning impossible.

---

### 3.5 Final FF vs Steps: Clusters and Trends

In **Figure 1** (by `Network`):

- **`net_small_dominated`** forms a dense cluster at:
  - `Final FF` ≈ 0.17–0.25,  
  - `Last Step` ≈ 100–140 (especially for `Medium` distance).  

- **`net_mix_balanced_fastcool`** occupies a region of **high error** (`Final FF` > 0.6) with moderate steps, illustrating poor “prunability” under residual stress.

- **`net_midband_dominated`** and **`net_mix_balanced_slowcool`** mostly live in the region of **high Steps** (≥ 120) and **mid-range FF** (~0.3–0.5).

In **Figure 2** (by `Distance`):

- The cluster for `Small` distance is biased toward **high FF** and lower `Last Step`.  
- `Medium` and `Large` spread into regions of **low FF** but at higher pruning costs.

---

### 3.6 Stopping Criteria

Mean `Final FF` and `Last Step` grouped by `Reason Stop`:

| Reason Stop               | Final FF (mean) | Last Step (mean) | Count |
|---------------------------|-----------------|------------------|-------|
| `NO_IMPROVEMENT_ON_FF`      | **0.415**           | 111.5            | 154   |
| `NO_PRUNING_ALL_PROTECTED`  | **0.642**           | 103.2            | 116   |


![Figure 6 – Mean Final FF and Last Step by Stop Reason](assets/fig6_ff_steps_by_reason.png)

Interestingly:

- The **mean number of steps** is almost identical for both stopping reasons.
- However, the **mean error is much worse** when the stop reason is `NO_PRUNING_ALL_PROTECTED`.

This indicates that:

> The limiting factor is not how many steps the algorithm *tries* to take, but whether it is **allowed to prune the right bonds**. Overly restrictive protection patterns can completely block improvement even if the optimizer runs for many steps.

---

## 4. Physical Interpretation

Here I connect the numerical results to simple structural properties of each network.

- **`net_small_dominated`**  
  - Many small particles → very **dense** network with many possible paths to carry load.  
  - The network can lose many bonds and still stay connected.  
  - As a result, it is the easiest to tune: it achieves the **lowest average `Final FF`**, especially for `Medium` distance.

- **`net_mix_balanced_slowcool`**  
  - Slowly cooled → structure already **relaxed and stable**, with low internal stress.  
  - Because it starts “well organized”, the optimizer needs to remove many bonds to change how it deforms.  
  - This explains the combination **high `Last Step` + reasonably low `Final FF`**: it works well, but at a higher pruning cost.

- **`net_midband_dominated`**  
  - Mostly mid-size particles → **medium density** and fairly regular structure.  
  - There are many similar ways for forces to flow through the network.  
  - The optimizer needs to cut many bonds to break this symmetry and create a preferred direction of deformation, which explains the **good `Final FF` but high number of steps**.

- **`net_mix_balanced_fastcool`**  
  - Same composition as `slowcool`, but cooled quickly → **high residual stress** and “frozen” local patterns.  
  - When bonds are removed, the structure relaxes in **irregular ways**, not always helping the target behavior.  
  - Therefore, even after several pruning steps, the network often stays far from the target, giving **high `Final FF`** on average.

- **`net_polydisperse_wide`**  
  - Wide distribution of particle sizes → **high disorder**.  
  - Some zones become strong bottlenecks, others are weak; stresses are very uneven.  
  - Sometimes pruning helps (when it hits the right bottlenecks), sometimes it makes things worse (when it breaks key paths), leading to **mid-level performance with high variability**.

- **`net_large_dominated`**  
  - Almost the opposite of `net_small_dominated`: many large particles and fewer small ones → **sparser network** with fewer bonds.  
  - Even so, the optimizer can reach low errors in the best cases (`Final FF` ≈ 0.25, and ≈ 0.32 on average for `Large` distance).  
  - The results suggest there is a **small set of critical bonds** that must remain prunable to reach the 5:1 strain ratio.  
  - If protected areas avoid these bonds (e.g. `Back Source`, `Small Center`, central lines), different runs still converge to similar good solutions.  
  - If protections cover these zones (`Back Target`, `Border`, especially `Disperced Big`), `Final FF` increases a lot (up to ~0.7), showing that **sparse networks are very sensitive to which bonds can be edited**.

- **`net_soft_contacts`**  
  - Lower normal stiffness `Kn` → each bond is **softer**, and the whole network deforms easily.  
  - This makes it harder to create a strong contrast between source and target: even after pruning many bonds, deformation tends to spread everywhere.  
  - The best results (`Final FF` ≈ 0.27–0.28) appear when protected areas like `Disperced Small` or small central regions keep **little “anchors” of stiffness** across the structure. These anchors help the optimizer focus flexibility along one main path between source and target.  
  - The worst cases happen for `Small` distance with protections like `Horizontal Line`: source and target are very close and separated by a rigid band, so they deform almost together, giving `Final FF` close to 1.  
  - Overall, this network shows that in a very soft material you need **both geometry and a few rigid anchors** to channel deformation in the right place.

- **`net_low_damp_relax`**  
  - Lower damping → the system **oscillates more** before it relaxes after each bond removal.  
  - This gives the optimizer more chances to explore different deformation modes before stopping.  
  - As a result, it often reaches **reasonably low `Final FF`**, but usually with a relatively high number of steps.

- **Protected areas (general behavior)**  
  - Compact protections like `Small Center` or `Back Source` keep a **core structure** intact but still leave a ring of bonds that can be pruned. This gives the optimizer enough freedom to reorganize load paths.  
  - Large or widely spread protections like `Disperced Big` and `Border` **freeze many important bonds** all over the network.  
  - In these cases, the optimizer cannot remove what it really needs, which matches the frequent `NO_PRUNING_ALL_PROTECTED` stops and `Final FF` values close to 1.

---

## 5. Key Takeaways

### 5.1 Best Combinations

- **Globally best combination:**  
  - **Network:** `net_small_dominated`  
  - **Distance:** `Medium`  
  - **Protected Area:** almost any pattern (performance is consistently good)  
  → `Final FF` ≈ **0.17–0.21** with a **moderate number of steps**.

- **Other strong combinations:**
  - `net_midband_dominated` + `Medium`  
    → `Final FF` ≈ **0.31**, high pruning cost, good example of “heavy but effective” optimization.  
  - `net_low_damp_relax` + `Large`  
    → `Final FF` ≈ **0.34**, with many steps, highlighting the role of dynamic relaxation.  
  - `net_large_dominated` + `Large`  
    → `Final FF` ≈ **0.32**, showing that even a sparse network can work well if the right bonds remain editable.  
  - `net_soft_contacts` + `Medium`  
    → `Final FF` ≈ **0.33**, showing that a soft network can still be made anisotropic when distance and protection are chosen carefully.

### 5.2 Worst Combinations

- Any `Network` + **`Disperced Big`** (especially with `Medium` or `Large` distance):  
  - Often ends with `NO_PRUNING_ALL_PROTECTED` and `Final FF` ≈ 0.99.  
  - This is a clear example of how **too much protection** can completely block optimization.

- `net_mix_balanced_fastcool` + `Medium`:  
  - Mean `Final FF` ≈ **0.99**, combining **high residual stress with poor prunability**.

- **`net_soft_contacts` + `Small` distance** is also systematically bad:  
  - Mean `Final FF` ≈ **0.75**.  
  - The material is very soft and source/target are close, so lines or other protections tend to lock them together and prevent a strong strain contrast.

### 5.3 Design Insights

- If the main goal is **low error (`Final FF`) and we accept more pruning steps**, then:
  - Prefer **densely connected networks** (`net_small_dominated`, `net_mix_balanced_slowcool`, `net_midband_dominated`).  
  - Use distances **`Medium` or `Large`**.  
  - Use protected areas like `Small Center`, `Back Source`, or simply `Control` (no protection).

- If **pruning must be limited** (e.g. computational cost), then:
  - Use `Small` distance or stricter protections,  
  - But be ready to accept **larger final errors**.

In short, the study shows that:

- The easier a network is to reconfigure (dense, not over-protected, not strongly stressed),  
- the more the optimizer can **shape the mechanical response** toward the desired 5:1 strain ratio.

Dense but not over-protected networks are the most “optimizable”; highly stressed or heavily protected networks tend to remain trapped in **suboptimal states**.

Ultimately, this study shows that **microstructure, distance layout, and protected-area design act together** in controlling how well the pruning algorithm can enforce a target mechanical response. Dense, well-connected networks with carefully chosen distances (`Medium`/`Large`) and light or localized protection (`Control`, `Back Source`, `Small Center`) give the optimizer enough freedom to redistribute stiffness and concentrate deformation where needed. In contrast, networks that are highly stressed (fast quench, strong disorder) or subject to very aggressive protection patterns (`Disperced Big`, `Border`) lose those degrees of freedom and end up effectively “frozen” in configurations that do not match the desired 5:1 strain ratio.

From a design perspective, the message is simple: if we want a network that can be tuned mechanically by bond pruning, we should aim for **high connectivity, moderate geometric separation between source and target, and minimal over-protection**. When these conditions are met, many different pruning paths can lead to a good solution. When they are not, even long optimization runs struggle to escape **suboptimal states**.


---