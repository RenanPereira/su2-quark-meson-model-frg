
## Evaluating extrema points of the effective potential in the infrared

After solving the flow equations from the UV down to the IR, the extrema points of the effective potential must be calculated. This is calculated using the following algorithm:
1. The derivative of the effective potential (including the symmetry breaking term) with respect to the sigma field is calculated using the same finite differences rule used in the partial differential equation solver;
2. Guesses are saved for the extrema points: the grid point immediately before the change of sign of the derivative calculated above;
3. The extrema points are calculated by simple linear interpolation of the derivative calculated above: the extrema points correspond to the zeroes of the derivative.
Taking this into consideration, near the change of sign we consider a simple linear polynomial of the form: $\partial_\sigma U_{k=k_\mathrm{IR}} (\sigma) = U'(\sigma) = m \sigma + b$. At the guess (grid point before the derivative changes sign), $\sigma_g$, the function has the value $U'(\sigma_g)$ (calculated in point 1). Likewise, after the guess, at $\sigma_{g+1}$, the function changed sign and as the value $U'(\sigma_{g+1})$. Having these four values, we can solve the following system of equations to get the values of $m$ and $b$:
$$
\begin{align*}
U'(\sigma_{g}) = m \sigma_g + b
\\
U'(\sigma_{g+1}) = m \sigma_{g+1} + b
\end{align*}
$$
Solving this system yields the following solutions:
$$
\begin{align*}
m = \frac{ U'(\sigma_{g}) - U'(\sigma_{g+1}) }{ \sigma_{g} - \sigma_{g+1} }
\\
b = \frac{ \sigma_{g} U'(\sigma_{g+1}) - \sigma_{g+1} U'(\sigma_{g}) }{ \sigma_{g} - \sigma_{g+1} }
\end{align*}
$$
At the extrema points, $\partial_\sigma U_{k=k_\mathrm{IR}}(\sigma)|_{\sigma_\mathrm{E}}=0$. Hence, 
$$
\sigma_{\mathrm{E}} = - \frac{ b }{ m } = \frac{ \sigma_{g+1} U'(\sigma_{g}) - \sigma_{g} U'(\sigma_{g+1}) }{ U'(\sigma_{g}) - U'(\sigma_{g+1}) }
$$

The value of the effective potential at the extrema points, including the symmetry breaking term, $U_{k=k_\mathrm{IR}}(\sigma_\mathrm{E})$, can be calculated by using the GSL interpolations functions or a custom interpolation. For the case of a custom interpolation, since the value of the potential at $\sigma_{\mathrm{E}}$ corresponds to an extrema, we can use a quadratic polynomial to fit the data around this value. Using the fact that $\partial_\sigma U_{k=k_\mathrm{IR}}(\sigma)|_{\sigma_\mathrm{E}}=0$ and the values at the previously calculated guess points fully determines the fitting quadratic polynomial. Hence, near the extrema, we assume that the IR potential takes the following form:
$$
U_{k=k_\mathrm{IR}}(\sigma) = A \sigma^2 + B \sigma + C
$$
At the extrema, $\partial_\sigma U_{k=k_\mathrm{IR}}(\sigma)|_{\sigma_\mathrm{E}}=0$, this results in the following equation:
$$
2A \sigma_\mathrm{E} + B = 0
$$
Which implies:
$$
B = -2 A \sigma_\mathrm{E}
$$
Using this value for $B$ and the quadratic polynomial for the potential at the points $\sigma_g$ and $\sigma_{g+1}$, one can write the following system of equations for the parameters $A$ and $C$:
$$
\begin{align*}
U_{k=k_\mathrm{IR}}(\sigma_{g}) = U_{g} = A (\sigma^2_{g} - 2 \sigma_\mathrm{E} \sigma_{g}) + C
\\
U_{k=k_\mathrm{IR}}(\sigma_{g+1}) = U_{g+1} = A ( \sigma^2_{g+1} - 2 \sigma_\mathrm{E} \sigma_{g+1} ) + C
\end{align*}
$$
Solving this system yields:
$$
\begin{align*}
A = \frac{ U_{g} - U_{g+1} }{ ( \sigma_{g} - \sigma_{g+1} ) ( \sigma_{g} + \sigma_{g+1} - 2  \sigma_\mathrm{E} ) }
\\
C = \frac{ \sigma_{g} U_{g+1} ( \sigma_{g} - 2 \sigma_\mathrm{E} ) - \sigma_{g+1} U_{g} ( \sigma_{g+1} - 2 \sigma_\mathrm{E} ) }{ ( \sigma_{g} - \sigma_{g+1} ) ( \sigma_{g} + \sigma_{g+1} - 2 \sigma_\mathrm{E} ) }
\end{align*}
$$
Thus, after this quadratic fit (substituting the values for $A$, $B$ and $C$), the value of the potential at the extrema can be approximated by:
$$
U_{k=k_\mathrm{IR}}(\sigma_{\mathrm{E}}) = \frac{ U_{g+1} ( \sigma_{g}-\sigma_{\mathrm{E}})^2- U_{g} (\sigma_{g+1}-\sigma_{\mathrm{E}})^2}{(\sigma_{g}-\sigma_{g+1}) (\sigma_{g}+\sigma_{g+1} - 2 \sigma_{\mathrm{E}})}
$$
