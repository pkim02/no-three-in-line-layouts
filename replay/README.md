# Replaying the integer cover certificates

The replay accepts a text file of hints. Each header contains three integers, the height parameter $H$, the minor gcd $s$ and a row count $r$. The next $r$ lines each specify one proposed cover. Empty lines inside the block count as covers.

List the positive divisors $d_0,\ldots,d_{N-1}$ of $H$ in increasing order. Each line consists of zero or more pairs of integers, a zero-based row number and a nonnegative weight in units of $1/12000$.

- Row $i$ with $0\le i<N$ covers all labels divisible by $d_i$.
- Row $N+i$ covers all labels dividing $d_i$. This is an output multiple constraint with divisor $H/d_i$.
- For each label, fill any shortfall to 12,000 using its individual bound. The resulting cover is valid regardless of the quality of the supplied hints.

A case can be discarded if one such cover has total cost strictly below $12000(n+2)$. The replay reconstructs the costs and checks the comparison using integer arithmetic. Empty covers can suffice when the sum of all individual bounds is already small.

## How this check differs

The main program groups adjacent side lengths. The replay checks every remaining side length separately. It calculates the common-residue maximum for two nested intervals by testing their two left endpoints as representative phases. In the last step it bins literal grid cells by projection and congruence. The main program instead constructs the allowed points of each signed height by clipping an arithmetic progression to the square.

Both implementations use the same reduction to divisors, the same mathematical line bounds and cover hints from the first implementation. Neither checks the written mathematical argument.

## Running the replay

Use Python 3.10 or later with NumPy, leave assertions enabled, and run the commands from the repository root.

~~~sh
c++ -O3 -std=c++20 replay/literal.cpp -o replay/literal
python3 replay/audit.py
~~~

The reference run checked 1,518 parameter pairs and 3,236 cases requiring directions. Its last line reports 957 as the largest possible coordinate diameter. This corresponds to side 958.
