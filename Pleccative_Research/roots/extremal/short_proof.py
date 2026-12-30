p = [400,426,427,430,434,435,436,438,445,453,455,457,460,
     500,535,540,547,555,570,590,597,600,640,680,800,1100]

def ray(x):
    c, r = 0, 1000**8
    for j in range(1, 9):
        k = j % 3
        v = (2 if j == 1 else 1) * x**j * 1000**(8-j)
        if k == c:
            r += v
        elif r > v:
            r -= v
        else:
            c, r = k, v-r
    assert r > 0
    return c

labels = [ray(x) for x in p]
assert all(a != b for a, b in zip(labels, labels[1:]))
print("Verified",len(labels)-1,"disjoint intervals containing positive roots.")
