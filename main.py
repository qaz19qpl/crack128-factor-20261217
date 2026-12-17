import os
from math import gcd, isqrt

# Product of all primes below 1000: one gcd tells whether n has a small factor.
PRIM = 19590340644999083431262508198206381046123972390589368223882605328968666316379870661851951648789482321596229559115436019149189529725215266728292282990852649023362731392404017939142010958261393634959471483757196721672243410067118516227661133135192488848989914892157188308679896875137439519338903968094905549750386407106033836586660683539201011635917900039904495065203299749542985993134669814805318474080581207891125910
# lcm(1..1000), the Pollard p-1 stage-1 exponent for bound 1000.
L1 = 7128865274665093053166384155714272920668358861885893040452001991154324087581111499476444151913871586911717817019575256512980264067621009251465871004305131072686268143200196609974862745937188343705015434452523739745298963145674982128236956232823794011068809262317708861979540791247754558049326475737829923352751796735248042463638051137034331214781746850878453485678021888075373249921995672056932029099390891687487672697950931603520000
# lcm(1..5000) // lcm(1..1000): raises a stage-1 residue to bound 5000.
RATIO = 5411213962823917840878877745231632177283824701243896089618998913892292236425545497592532673976680916684767492629115646448364827403516149597962797122422373982814629264297490929880685248209426998742380321941202687335655038781325527609668790213977693784054326381105713058653386154071688802358572682097126383087667615567239024293022340854022330041022508207846932927492285807301336478439715377174394823797322406485049689042469317278432798150903408509238727215158925118643233107261217101314814075199221401036167480328631384994895682956940642508396691517087563042477181908736315577561466911264978761917982324684803525285517362167015709765098825393675907416469877116706536703801692739705563041904216882029728065193802263460718592273142696275669675725512833002553511323138603860389419937844167222488854630916940774279353429486093243925336037049321013657863546904392802214723666725231969787344478083139097515220578985269771816650202535089740062725054313838774021283761537381127229248325643440040178817011531825694954645132447460080635097047189062903662699348725626126381435174231538073603295131577630184584694047157492815743567331324544735622557569465390766086920424273263363529826892193159469867154511937556801809465596028293215020314878623346783476418132969860782954041376016955384514494085827813302119042745107834508181076965656255461963091902235382471026124563975511118097164107154960265912075983743099889589397651058688758203251049326484524019263353586887410523212924119980208408402565173813394848027545587515266403626974410758583175966571272611956366655642396470351816840904352959625955019621934648874131146957677128496005564442477290732674768696586470251870025040337704377516336059359778468693522143470648064877420037105131134729142511036760

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_small = None


def small_primes():
    global _small
    if _small is None:
        s = bytearray(b"\x01") * 1000
        s[0:2] = b"\x00\x00"
        for i in range(2, 32):
            if s[i]:
                s[i * i:1000:i] = b"\x00" * ((999 - i * i) // i + 1)
        _small = [i for i in range(1000) if s[i]]
    return _small


def is_prime(n):
    # n is coprime to every prime below 1000 (or a factor of such a number).
    if n < 2:
        return False
    d = n - 1
    s = ((d & -d).bit_length() - 1)
    d >>= s
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def brent(n, c):
    # Pollard rho with Brent's cycle search; yields the current window size
    # after each batch so the caller can interleave cheaper tests, and
    # returns a nontrivial factor (or n itself on failure).
    y = 2
    r = 1
    g = 1
    x = y
    ys = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = r - k
            if lim > 256:
                lim = 256
            q = 1
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += 256
            if g == 1:
                yield r
        r <<= 1
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    return g


def split(n):
    # n composite, coprime to small primes; return a nontrivial factor.
    root = isqrt(n)
    if root * root == n:
        return root
    c = 1
    while True:
        gen = brent(n, c)
        c += 1
        try:
            if n.bit_length() > 40:
                # Let rho run a little first: a smallish factor shows up
                # there for less than a p-1 stage costs.  If the window
                # grows past each threshold, pause rho and try p-1 with
                # a growing smoothness bound (built-in pow does the work
                # in C), then resume rho where it left off.
                r = next(gen)
                while r < 2048:
                    r = next(gen)
                a = pow(2, L1, n)
                g = gcd(a - 1, n)
                if 1 < g < n:
                    return g
                if g == n:
                    g = gcd(pow(3, L1, n) - 1, n)
                    if 1 < g < n:
                        return g
                else:
                    while r < 8192:
                        r = next(gen)
                    g = gcd(pow(a, RATIO, n) - 1, n)
                    if 1 < g < n:
                        return g
            while True:
                next(gen)
        except StopIteration as done:
            g = done.value
            if 1 < g < n:
                return g
            # g == n: unlucky polynomial, retry with the next c.


def factor(n, out):
    g = gcd(n, PRIM)
    if g > 1:
        # g is the product of the distinct small primes dividing n; walk
        # only those, and stop as soon as g is used up.
        for p in small_primes():
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if n == 1:
            return
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
        else:
            d = split(m)
            stack.append(d)
            stack.append(m // d)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    for token in data[1:1 + count]:
        n = int(token)
        line = cache.get(n)
        if line is None:
            out = []
            factor(n, out)
            out.sort()
            line = " ".join(map(str, out))
            cache[n] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
