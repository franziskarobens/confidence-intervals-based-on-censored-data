
from utils import Sample, Limits
from Sundberg import sundberg_type_I, sundberg_type_II 
from pivoting_with_censopy import find_CI_pivoting_with_censopy
from Lindqvist import lindqvist_monte_carlo

X_introduction = (0.01, 0.09, 0.20, 0.25, 0.39, 0.76, 0.82, 0.84, 1.74, 2.50)
X_kalbfleisch = (4, 5, 8, 11, 20, 29, 35, 40, 66, 70)
X = X_kalbfleisch
c = 75
r = 5
alpha = 0.1

sample_type1   = Sample.from_lifetimes(X, "type1",   c=c)
sample_type2   = Sample.from_lifetimes(X, "type2",   r=r)
sample_hybrid1 = Sample.from_lifetimes(X, "hybrid1", c=c, r=r)
sample_hybrid2 = Sample.from_lifetimes(X, "hybrid2", c=c, r=r)



def apply_all_methods_type1(sample, c, alpha):
    X = sample.X
    MLE, R = sample.MLE, sample.R

    C1_II = sundberg_type_II.CI(method_nr = 1, alpha=alpha, r=R, theta_is_rate = False)
    C2_II = sundberg_type_II.CI(method_nr = 2, alpha=alpha, r=R, theta_is_rate = False)
    C3_II = sundberg_type_II.CI(method_nr = 3, alpha=alpha, r=R, theta_is_rate = False)
    C4_II = sundberg_type_II.CI(method_nr = 4, alpha=alpha, r=R, theta_is_rate = False)
    C5_II = sundberg_type_II.CI(method_nr = 5, alpha=alpha, r=R, theta_is_rate = False)
    C6_II = sundberg_type_II.CI(method_nr = 6, alpha=alpha, r=R, theta_is_rate = False)
    C7_II = sundberg_type_II.CI(method_nr = 7, alpha=alpha, r=R, theta_is_rate = False)


    cis = {
        "C1 (Type I)":  sundberg_type_I.CI(method_nr = 1, n=sample.n, c=c, X=X, alpha=alpha, theta_is_rate = False),
        "C2 (Type I)":  sundberg_type_I.CI(method_nr = 2, n=sample.n, c=c, X=X, alpha=alpha, theta_is_rate = False),
        "C3 (Type I)":  sundberg_type_I.CI(method_nr = 3, n=sample.n, c=c, X=X, alpha=alpha, theta_is_rate = False),
        "C4 (Type I)":  sundberg_type_I.CI(method_nr = 4, n=sample.n, c=c, X=X, alpha=alpha, theta_is_rate = False),
        "C1 (Type II)": Limits(C1_II[0] * MLE, C1_II[1] * MLE),
        "C2 (Type II)": Limits(C2_II[0] * MLE, C2_II[1] * MLE),
        "C3 (Type II)": Limits(C3_II[0] * MLE, C3_II[1] * MLE),
        "C4 (Type II)": Limits(C4_II[0] * MLE, C4_II[1] * MLE),
        "C5":           Limits(C5_II[0] * MLE, C5_II[1] * MLE),
        "C6":           Limits(C6_II[0] * MLE, C6_II[1] * MLE),
        "C7":           Limits(C7_II[0] * MLE, C7_II[1] * MLE),
        "Pivoting CDF": find_CI_pivoting_with_censopy(data=sample, alpha=alpha, scheme="type1", c=c),
        "DGF MC (k=5, m=99)":   lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="type1", k=5,  m=99,  c=c, seed=2026),
        "DGF MC (k=50, m=999)": lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="type1", k=50, m=999, c=c, seed=2026),
    }
    return cis
    

def apply_all_methods_type2(sample, r, alpha):
    MLE = sample.MLE
    C1_II = sundberg_type_II.CI(method_nr = 1, alpha=alpha, r=r, theta_is_rate = False)
    C2_II = sundberg_type_II.CI(method_nr = 2, alpha=alpha, r=r, theta_is_rate = False)
    C3_II = sundberg_type_II.CI(method_nr = 3, alpha=alpha, r=r, theta_is_rate = False)
    C4_II = sundberg_type_II.CI(method_nr = 4, alpha=alpha, r=r, theta_is_rate = False)
    C5_II = sundberg_type_II.CI(method_nr = 5, alpha=alpha, r=r, theta_is_rate = False)
    C6_II = sundberg_type_II.CI(method_nr = 6, alpha=alpha, r=r, theta_is_rate = False)
    C7_II = sundberg_type_II.CI(method_nr = 7, alpha=alpha, r=r, theta_is_rate = False)

    cis = {
        "C1 (Type II)": Limits(C1_II[0] * MLE, C1_II[1] * MLE),
        "C2 (Type II)": Limits(C2_II[0] * MLE, C2_II[1] * MLE),
        "C3 (Type II)": Limits(C3_II[0] * MLE, C3_II[1] * MLE),
        "C4 (Type II)": Limits(C4_II[0] * MLE, C4_II[1] * MLE),
        "C5":           Limits(C5_II[0] * MLE, C5_II[1] * MLE),
        "C6":           Limits(C6_II[0] * MLE, C6_II[1] * MLE),
        "C7":           Limits(C7_II[0] * MLE, C7_II[1] * MLE),
        "Pivoting CDF": find_CI_pivoting_with_censopy(data=sample, alpha=alpha, scheme="type2", r=r),
        "DGF MC (k=5, m=99)":   lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="type2", k=5,  m=99,  r=r, seed=2026),
        "DGF MC (k=50, m=999)": lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="type2", k=50, m=999, r=r, seed=2026),
    }
    return cis   


def apply_all_methods_hybrid1(sample, r, c, alpha):
    MLE = sample.MLE

    cis = {
        "Pivoting CDF": find_CI_pivoting_with_censopy(data=sample, alpha=alpha, scheme="hybrid1", r=r, c=c),
        "DGF MC (k=5, m=99)":   lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="hybrid1", k=5,  m=99,  r=r, c=c, seed=2026),
        "DGF MC (k=50, m=999)": lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="hybrid1", k=50, m=999, r=r, c=c, seed=2026),
    }
    return cis  


def apply_all_methods_hybrid2(sample, r, c, alpha):
    MLE, r = sample.MLE, sample.R

    cis = {
        "Pivoting CDF": find_CI_pivoting_with_censopy(data=sample, alpha=alpha, scheme="hybrid2", r=r, c=c),
        "DGF MC (k=5, m=99)":   lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="hybrid2", k=5,  m=99,  r=r, c= c, seed=2026),
        "DGF MC (k=50, m=999)": lindqvist_monte_carlo.dgf_mc_CI(T=MLE, n=sample.n, scheme="hybrid2", k=50, m=999, r=r, c=c, seed=2026),
    }
    return cis   


def print_cis(cis, digits=2):
    width = max(len(name) for name in cis)
    for name, ci in cis.items():
        lower, upper = (float(v) for v in ci)
        print(f"{name:<{width}}  [{lower:.{digits}f}, {upper:.{digits}f}]  "
              f"length = {upper - lower:.{digits}f}")



print("Type 1:")
print_cis(apply_all_methods_type1(sample=sample_type1, c = c, alpha = alpha))
print("Type 2:")
print_cis(apply_all_methods_type2(sample=sample_type2, r = r, alpha = alpha))
print("Hybrid 1:")
print_cis(apply_all_methods_hybrid1(sample=sample_hybrid1, c = c, r = r, alpha = alpha))
print("Hybrid 2:")
print_cis(apply_all_methods_hybrid2(sample=sample_hybrid2, c = c, r = r, alpha = alpha))