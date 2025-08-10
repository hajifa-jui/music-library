# Find a Median String

BA2b

```
k = int(input())
dna = []
while True:
  s = input()
  if s == '':
    break
  dna.append(s)

k_mers = ['']
for i in range(k):
    k_mers = [j+k for j in "ACGT" for k in k_mers]

def hamdis(pat1, pat2):
    cnt = 0
    for i in range(len(pat1)):
        if pat1[i] != pat2[i]:
            cnt += 1
    return cnt

def minhamdis(str, pat):
    ans = 100
    for i in range(len(str)-len(pat)+1):
        ans = min(ans, hamdis(str[i:i+len(pat)], pat))
    return ans

med_str = {}
for i in k_mers:
    med_str[i] = 0
    for j in dna:
        med_str[i] += minhamdis(j, i)

mi = min(med_str.values())

for i in med_str:
  if med_str[i] == mi:
    print(i)
    break
```

***Profile*-most Probable *k*-mer Problem:**

Ba2c

```
dna = input()
k = int(input())

profile_mat = []

for _ in range(4):
  profile_mat.append(list(map(float, input().split())))

ans = ""
val = -1
btoi = {'A':0, 'C':1, 'G':2, 'T':3}

for i in range(len(dna)-k+1):
  temp_s = dna[i:i+k]
  temp_val = 1
  for j in range(k):
    temp_val *= profile_mat[btoi[temp_s[j]]][j]
  if val < temp_val:
    val = temp_val
    ans = temp_s

print(ans)
```

**Find All Occurrences of a Pattern in a String:**

Ba2d

```
k, t = map(int, input().split())
dna_seq = []
for _ in range(t):
  dna_seq.append(input())

def get_profile_matrix(motifs):
    col = len(motifs[0])
    row = len(motifs)
    profile = {'A':[0]*col, 'C':[0]*col, 'G':[0]*col, 'T':[0]*col}

    for i in range(col):
        for j in range(row):
            profile[motifs[j][i]][i] += 1
    for i in "ACGT":
        for j in range(col):
            profile[i][j] /= row

    return profile

def get_probable_kmer(Profile, s, k):
    ans = s[0:k]
    val = -1
    for i in range(len(s)-k+1):
        temp_s = s[i:i+k]
        temp_val = 1
        for idx, j in enumerate(temp_s):
            temp_val *= Profile[j][idx]

        if val < temp_val:
            val = temp_val
            ans = temp_s
    return ans

def Best_Score(Motifs1, Motifs2):
    def score_motifs(Motifs):
        col = len(Motifs[0])
        row = len(Motifs)
        score = 0

        for i in range(col):
            c = {'A':0, 'C':0, 'G':0, 'T':0}
            for j in range(row):
                c[Motifs[j][i]] += 1
            score += row-max(c.values())

        return score

    score1 = score_motifs(Motifs1)
    score2 = score_motifs(Motifs2)

    return Motifs2 if score1 > score2 else Motifs1

BestMotifs = [i[0:k] for i in dna_seq]

for i in range(len(dna_seq[0])-k+1):
    Motif = dna_seq[0][i:i+k]
    motifs = [Motif]
    for j in range(1, t):
        Profile = get_profile_matrix(motifs)
        P_kmer = get_probable_kmer(Profile, dna_seq[j], k)
        motifs.append(P_kmer)

    BestMotifs = Best_Score(BestMotifs, motifs)

for i in BestMotifs:
  print(i)
```

**Clump Finding Problem:**

ba2e

```
k, t = map(int, input().split())
dna_seq = []
for _ in range(t):
  dna_seq.append(input())

def get_profile_matrix(motifs):
    col = len(motifs[0])
    row = len(motifs)
    profile = {'A':[1]*col, 'C':[1]*col, 'G':[1]*col, 'T':[1]*col}

    for i in range(col):
        for j in range(row):
            profile[motifs[j][i]][i] += 1
    for i in "ACGT":
        for j in range(col):
            profile[i][j] /= row+4

    return profile

def get_probable_kmer(Profile, s, k):
    ans = s[0:k]
    val = -1
    for i in range(len(s)-k+1):
        temp_s = s[i:i+k]
        temp_val = 1
        for idx, j in enumerate(temp_s):
            temp_val *= Profile[j][idx]

        if val < temp_val:
            val = temp_val
            ans = temp_s
    return ans

def Best_Score(Motifs1, Motifs2):
    def score_motifs(Motifs):
        col = len(Motifs[0])
        row = len(Motifs)
        score = 0

        for i in range(col):
            c = {'A':0, 'C':0, 'G':0, 'T':0}
            for j in range(row):
                c[Motifs[j][i]] += 1
            score += row-max(c.values())

        return score

    score1 = score_motifs(Motifs1)
    score2 = score_motifs(Motifs2)

    return Motifs2 if score1 > score2 else Motifs1

BestMotifs = [i[0:k] for i in dna_seq]

for i in range(len(dna_seq[0])-k+1):
    Motif = dna_seq[0][i:i+k]
    motifs = [Motif]
    for j in range(1, t):
        Profile = get_profile_matrix(motifs)
        P_kmer = get_probable_kmer(Profile, dna_seq[j], k)
        motifs.append(P_kmer)

    BestMotifs = Best_Score(BestMotifs, motifs)

for i in BestMotifs:
  print(i)
```

**Implement *RandomizedMotifSearch :***

ba2f

```
import random

k, t = map(int, input().split())
dna_seq = [input() for _ in range(t)]

def get_profile_matrix(motifs):
    col = len(motifs[0])
    row = len(motifs)
    profile = {'A':[0]*col, 'C':[0]*col, 'G':[0]*col, 'T':[0]*col}

    for i in range(col):
        for j in range(row):
            profile[motifs[j][i]][i] += 1
    for i in "ACGT":
        for j in range(col):
            profile[i][j] /= row

    return profile

def get_profile_matrix_with_pseudocounts(motifs):
    col = len(motifs[0])
    row = len(motifs)
    profile = {'A':[1]*col, 'C':[1]*col, 'G':[1]*col, 'T':[1]*col}

    for i in range(col):
        for j in range(row):
            profile[motifs[j][i]][i] += 1
    for i in "ACGT":
        for j in range(col):
            profile[i][j] /= (row+4)

    return profile

def get_probable_kmer(Profile, s, k):
    ans = s[0:k]
    val = -1
    for i in range(len(s)-k+1):
        temp_s = s[i:i+k]
        temp_val = 1
        for idx, j in enumerate(temp_s):
            temp_val *= Profile[j][idx]

        if val < temp_val:
            val = temp_val
            ans = temp_s
    return ans

def Score(Motifs):
    col = len(Motifs[0])
    row = len(Motifs)
    score = 0

    for i in range(col):
        c = {'A':0, 'C':0, 'G':0, 'T':0}
        for j in range(row):
            c[Motifs[j][i]] += 1
        score += row-max(c.values())

    return score

best_result = None
best_score = float('inf')

for _ in range(1000):
    BestMotifs = [i[random.randint(0, len(i)-k):][:k]   for i in dna_seq]

    while True:
        Profile = get_profile_matrix_with_pseudocounts(BestMotifs)
        Motifs = [get_probable_kmer(Profile, i, k) for i in dna_seq]

        if Score(Motifs) < Score(BestMotifs):
            BestMotifs = Motifs
        else:
            break

    current_score = Score(BestMotifs)
    if current_score < best_score:
        best_score = current_score
        best_result = BestMotifs

for i in best_result:
  print(i)
```

**Implement *GibbsSampler :***

ba2g

```
import random

k, t, N = map(int, input().split())
dna_seq = [input() for _ in range(t)]

def get_profile_matrix_with_pseudocounts(motifs):
    col = len(motifs[0])
    row = len(motifs)
    profile = {'A':[1]*col, 'C':[1]*col, 'G':[1]*col, 'T':[1]*col}

    for i in range(col):
        for j in range(row):
            profile[motifs[j][i]][i] += 1
    for i in "ACGT":
        for j in range(col):
            profile[i][j] /= (row+4)

    return profile

def get_random_kmer(Profile, s, k):
    di =  {}
    for i in range(len(s)-k+1):
        temp_s = s[i:i+k]
        prob = 1.0
        for idx, j in enumerate(temp_s):
            prob *= Profile[j][idx]
        di[temp_s] = prob

    kmers = list(di.keys())
    probs = list(di.values())
    total = sum(probs)
    if total == 0:
        probs = [1/len(probs)] * len(probs)
    else:
        probs = [p / total for p in probs]

    return random.choices(kmers, weights=probs, k=1)[0]

def get_score(Motifs):
    col = len(Motifs[0])
    row = len(Motifs)
    score = 0

    for i in range(col):
        c = {'A':0, 'C':0, 'G':0, 'T':0}
        for j in range(row):
            c[Motifs[j][i]] += 1
        score += row-max(c.values())

    return score

best_result = None
best_score = float('inf')

for _ in range(20):
    BestMotifs = [i[random.randint(0, len(i)-k):][:k] for i in dna_seq]

    for j in range(N):
      i = random.randint(0, t-1)
      Motifs = [l for idx, l in enumerate(BestMotifs) if idx != i]
      Profile = get_profile_matrix_with_pseudocounts(Motifs)
      Motifs.insert(i, get_random_kmer(Profile, dna_seq[i], k))

      if get_score(Motifs) < get_score(BestMotifs):
          BestMotifs = Motifs

    current_score = get_score(BestMotifs)
    if current_score < best_score:
        best_score = current_score
        best_result = BestMotifs

for i in best_result:
  print(i)
```

**Compute the Number of Times a Pattern Appears in a Text:**

ba1a

```
text = 'GCGCG'
pattern = 'GCG'
count = 0

for i in range(len(text) - len(pattern) + 1):
    if text[i:i+len(pattern)] == pattern:
        count += 1

print(count)

```

**Find the Most Frequent Words in a String :**

ba1b

```
s = 'ACGTTGCATGTCGCATGATGCATGAGAGCT'
k = 4
c = {}
r = []

for i in range(len(s) - k + 1):
    p = s[i:i + k]
    if p in c:
        c[p] += 1
    else:
        c[p] = 1

m = max(c.values())

for p in c:
    if c[p] == m:
        r.append(p)

for x in r:
    print(x)

```

**Find the Reverse Complement of a String:**

ba1c

```
s = "AAAACCCGGT"
r = ""

for i in range(len(s)):
  if s[i] == "A":
    r += "T"
  if s[i] == "C":
    r += "G"
  if s[i] == "G":
    r += "C"
  if s[i] == "T":
    r += "A"

print(r[::-1])

```

**Find All Occurrences of a Pattern in a String:**

ba1d

```
p = 'ATAT'
s = 'GATATATGCATATACTT'
l = []

for i in range(len(s) - len(p) + 1):
  if s[i:i + len(p)] == p:
    l.append(i)

for pos in l:
  print(pos, end=' ')

```

**Find Patterns Forming Clumps in a String:**

ba1e

```
s = 'CGGACTCGACAGATGTGAAGAAATGTGAAGACTGAGTGAAGAGAAGAGGAAACACGACACGACATTGCGACATAATGTACGAATGTAATGTGCCTATGGC'
L = 75
k = 5
t = 4
r = set()

for i in range(len(s) - L + 1):
  window = s[i:i+L]
  counts = {}
  for j in range(L - k + 1):
    p = window[j:j+k]
    if p in counts:
      counts[p] += 1
    else:
      counts[p] = 1
  for p in counts:
    if counts[p] >= t:
      r.add(p)

for i in r:
  print(i)

```

**Find a Position in a Genome Minimizing the Skew :**

ba1f

```
s = 'CCTATCGGTGGATTAGCATGTCCCTGTACGTTTCGCCGCGAACTAGTTCACACGGCTTGATGGCAAATGGTTTTTCCGGCGACCGTAATCGTCCACCGAG'
l = []
d = {}
g = 0
c = 0
d[0] = 0

for i in range(len(s)):
  if s[i] == 'G':
    g += 1
  if s[i] == 'C':
    c += 1
  d[i+1] = g - c

m = min(d.values())

for i in range(len(s)+1):
  if d[i] == m:
    l.append(i)

for i in l:
  print(i)

```

**Compute the Hamming Distance Between Two Strings** 

ba1g

```
a = 'GGGCCGTTGGT'
b = 'GGACCGTTGAC'
d = 0

for i in range(len(a)):
  if a[i] != b[i]:
    d += 1

print(d)

```

**Find All Approximate Occurrences of a Pattern in a String**

ba1h

```
p = 'ATTCTGGA'
s = 'CGCCCGAATCCAGAACGCATTCCCATATTTCGGGACCACTGGCCTCCACGGTACGGACGTCAATCAAATGCCTAGCGGCTTGTGGTTTCTCCTACGCTCC'
d = 3
l = []

for i in range(len(s) - len(p) + 1):
  m = s[i:i+len(p)]
  c = 0
  for j in range(len(p)):
    if m[j] != p[j]:
      c += 1
  if c <= d:
    l.append(i)

for i in l:
  print(i)

```

**Find the Most Frequent Words with Mismatches in a String**

ba1i

```
s = 'ACGTTGCATGTCGCATGATGCATGAGAGCT'
k = 4
d = 1
f = {}

# count exact k-mers
for i in range(len(s) - k + 1):
  p = s[i:i+k]
  f[p] = f.get(p, 0) + 1

n = {}

# count approx matches
for x in f:
  for y in f:
    c = 0
    for i in range(k):
      if x[i] != y[i]:
        c += 1
    if c <= d:
      n[x] = n.get(x, 0) + f[y]

m = max(n.values())

# print result
for i in n:
  if n[i] == m:
    print(i, end=' ')

```

**Find Frequent Words with Mismatches and Reverse Complements**

ba1j

```
from collections import defaultdict
from itertools import product

text = "ACGTTGCATGTCGCATGATGCATGAGAGCT"
k, d = 4, 1
comp = {'A':'T', 'T':'A', 'C':'G', 'G':'C'}

def rev_comp(p):
    return ''.join(comp[n] for n in reversed(p))

freq = defaultdict(int)

for i in range(len(text) - k + 1):
    window = text[i:i+k]
    neighbors = set()

    # Generate neighbors within d mismatches
    for candidate in product("ACGT", repeat=k):
        cand = ''.join(candidate)
        mismatches = sum(1 for a,b in zip(window, cand) if a != b)
        if mismatches <= d:
            neighbors.add(cand)

    # Count neighbors and their reverse complements
    for n in neighbors:
        freq[n] += 1
        freq[rev_comp(n)] += 1

max_count = max(freq.values())
result = [p for p, c in freq.items() if c == max_count]

print(" ".join(sorted(result)))

```

**Generate the Frequency Array of a String**

ba1k

```
text = "ACGCGGCTCTGAAA"
k = 2
m = {'A':0, 'C':1, 'G':2, 'T':3}
freq = [0] * (4**k)

for i in range(len(text)-k+1):
    idx = 0
    for c in text[i:i+k]:
        idx = idx*4 + m[c]
    freq[idx] += 1

print(*freq)

```