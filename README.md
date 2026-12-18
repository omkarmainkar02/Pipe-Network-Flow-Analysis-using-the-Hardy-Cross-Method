# Pipe-Network-Flow-Analysis-using-the-Hardy-Cross-Method
• Programmed an iterative MATLAB solution for flow distribution in a multi-loop pipe network using the Hardy Cross method.

• Applied successive loop-flow corrections based on head-loss equations, with convergence and nodal continuity checks.

• Benchmarked computed flow rates against dataset results and visualised convergence across iterations.

MATLAB implementation of the Hardy Cross method for finding the flow in each pipe of a looped water distribution network.

Problem:
Water enters a network at one node and leaves at two others. The flow in each of the five pipes is unknown, so it is found iteratively.

<img width="257" height="161" alt="image" src="https://github.com/user-attachments/assets/dee6c811-977e-4378-95fe-f9aac299f4c1" />

Two conditions must hold:

1. **Continuity:** flow into a node equals flow out of it.
2. **Energy:** the head losses around any closed loop sum to zero.

Head loss in a pipe is modelled as `h = R * Q * |Q|`, where `R` is the pipe resistance.

## Method

1. Start with a guess that satisfies continuity.
2. For each loop, compute the correction

   `dQ = -sum(R*Q*|Q|) / sum(2*R*|Q|)`

3. Add `dQ` to every pipe in that loop (sign set by flow direction relative to the loop).
4. Repeat over all loops until `|dQ|` is below the tolerance.

Adding the same `dQ` to every pipe in a loop keeps continuity satisfied, so only the energy condition needs fixing. The correction is a Newton-Raphson step applied one loop at a time, and loops are updated sequentially (Gauss-Seidel style).

## Results

Converges in 7 iterations (tolerance 1e-6).

| Pipe | R | Flow | Direction |
|------|---|------|-----------|
| ab | 4 | 30.619 | a to b |
| ad | 5 | 29.381 | a to d |
| bd | 8 | 8.412 | b to d |
| bc | 5 | 22.207 | b to c |
| dc | 6 | 17.793 | d to c |

Both loop head-loss sums are near zero at the solution, and every node balances. The values match the worked solution in Example 6.7 of **Fluid Mechanics & Machinery M.K Khan**.

![Convergence](images/convergence.png)
![Network](images/network.png)

Original Book Iteration tables

<img width="355" height="227" alt="image" src="https://github.com/user-attachments/assets/8e3ced5e-9feb-4ad1-89ac-64bcc0cae3b2" />


## Usage

1. Open `hardy_cross.m` in MATLAB.
2. Press Run.

It prints the iteration table, final flows and checks to the command window, and saves two figures to `images/`.

To try another network, edit the input section at the top of the file:

- `pipes`: one row per pipe, `[from node, to node, R]`
- `Q0`: initial guess for each pipe, satisfying continuity
- `extFlow`: inflow (+) or outflow (-) at each node
- `loops`: nodes of each loop, listed clockwise

Tested with MATLAB R2026b. Local functions in scripts need R2016b or later.

## Limitations

- Loops are entered by hand.
- `R` is constant. In practice it depends on the friction factor, which varies with Reynolds number.
- Steady flow only. No pumps or valves.

## Possible extensions

- Detect loops automatically from the network graph.
- Use Darcy-Weisbach or Hazen-Williams head loss with a variable friction factor.
- Solve all loops simultaneously (full Newton-Raphson, or the Global Gradient Algorithm used by EPANET).
- Read the network from a CSV file.



