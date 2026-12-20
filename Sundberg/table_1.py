# Replicate Table 1 from Sundberg

import numpy as np
import sundberg_type_II
from utils import get_MLE

kalbfleisch_data = np.array([4, 5, 8, 11, 20, 29, 35, 40, 66, 70])
alpha = 0.05

# for left column, set t_c = 50
# for right column, set t_c = 75
t_c = 75

TTT, r, MLE = get_MLE(X = kalbfleisch_data, c = t_c, theta_is_rate=False)


# results for the parametrization 
print(f"\nRate = 1 / theta\nCensoring time t_c = {t_c}")
for m in range(1, 8):
    c_lower, c_upper = sundberg_type_II.CI(method_nr=m, r=r, alpha=alpha, theta_is_rate=False)
    print(f"C{m}: [{c_lower * MLE:.2f}, {c_upper * MLE:.2f}]")


# Results from the paper:

#          Interval     Cens. at 50               Cens. at 75
#          
#          C1           [9.67, 53.3]             [10.95, 46.7]
#          C2           [18.61, 102.6]           [17.78, 75.7]
#          C3           [15.75, 63.0]            [15.50, 53.5]
#          C4           [16.89, 69.3]            [16.39, 57.7]
#          C5           [16.92, 68.9]            [16.42, 57.5]
#          C6           [17.47, 73.0]            [16.86, 60.1]
#          C7           [16.69, 66.6]            [16.24, 56.0]       