import math
import re
from pathlib import Path

null = Path("results/paml/M0/M0_results.txt").read_text()
alternative = Path("results/paml/M2/M2_results.txt").read_text()

likelihood_pattern = r"lnL\(.*?\):\s+(\S+)"
null_likelihood = float(re.search(likelihood_pattern, null)[1])
alternative_likelihood = float(re.search(likelihood_pattern, alternative)[1])
overall = re.search(r"omega \(dN/dS\) =\s+(\S+)", null)[1]
ratios = re.search(r"w \(dN/dS\) for branches:\s+(\S+)\s+(\S+)", alternative)
background, diving = ratios.groups()

statistic = 2 * (alternative_likelihood - null_likelihood)
p_value = math.erfc(math.sqrt(statistic / 2))

print(f"M0 lnL: {null_likelihood}")
print(f"M2 lnL: {alternative_likelihood}")
print(f"Overall omega: {overall}")
print(f"Background omega: {background}")
print(f"Diving omega: {diving}")
print(f"Likelihood ratio: {statistic}")
print("Degrees of freedom: 1")
print(f"P-value: {p_value}")