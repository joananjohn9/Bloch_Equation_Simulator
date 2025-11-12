import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

x = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
y = np.array([
    4.3605081766075715e-23, 4.1602434398121545e-19, 1.5890102752359775e-18,
    3.3566417311693517e-18, 5.6056756374664e-18, 8.36619055150095e-18,
    1.1689392672097866e-17, 1.5790877359473445e-17, 2.1241158531652474e-17,
    2.1555394410208412e-17, 3.400319642363486e-17
])

def model(x, a):
    return a * x ** 2

params, _ = curve_fit(model, x, y)
a = params[0]
y_fit = model(x, a)

print(f"Best fit: y = {a:.6e} x^2")

plt.figure(figsize=(8,5))
plt.plot(x, y, 'ro', label='Data')
plt.plot(x, y_fit, 'b-', label=f'Fit: y = {a:.3e} x²')
plt.xlabel("x")
plt.ylabel("y")
plt.title("Quadratic Fit y = a x^2")
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()
