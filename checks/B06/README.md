# Calculations for Paper 06

Run with Python and SymPy, with assertions enabled. The reference run used CPython 3.14.3 and SymPy 1.14.0.

```text
python -B verify.py
python -B verify.py --rebuild
```

The first command reads [attachment.json](attachment.json), verifies its integer differential, and tests all the other displayed numerical claims. The second regenerates that same chain by elimination modulo 1009 and compares every coefficient before the integral checks. [replay.txt](replay.txt) records the reconstruction.

- Lowercase `a,b,c,d,e` denote the operators on `x,y,xx,xy,yy`. Uppercase `A` through `J` are the ten degree-one generators in the order of equation (4.3). A key in the JSON object is a tensor word. Its integer value is its coefficient. Missing words have coefficient zero.
- The spin recursion differentiates the universal moments in order `p(x),p(y),a,h,c`, then sets the means to zero. The centered determinant is `576(ac−h²)²`. The three ranks are 7, 8 and 10.
- In bidegree (4,4) the chain spaces have sizes 1,239, 1,079 and 157. The two rank lower bounds are 921 and 157. The supplied integral cycle has 433 nonzero entries with maximum absolute value 72. The coefficient of `abJ` is 6 and all incoming boundaries have zero coefficient there.
- The final check expands the corresponding three-bar chain in the two word factors. It has 1,328 nonzero terms, the indicated test coordinate is 9/16 and both multiplication faces vanish separately.

The proof of nonformality also uses the vanishing of the indeterminacy in Corollary 6.3. That step is an argument about the universal Tor coalgebra, independent of the finite word enumeration.
