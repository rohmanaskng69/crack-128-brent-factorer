# crack-128-brent-factorer: fastest Python factorer for up to 128 integers
# below 2^62. Pipeline: one primorial gcd strips every prime factor up to
# 2000, a deterministic Miller-Rabin gate (Sinclair bases, proven below
# 2^64) recognises primes, a perfect-square check shortcuts prime squares,
# and Pollard-Brent with batched gcd splits what is left. While Brent's
# window grows, staged Pollard p-1 attempts (smooth exponents to
# B = 500, 2000, 8000, 20000, evaluated by the C loop inside pow) catch
# factors whose p-1 is smooth long before the rho walk would collide.
import os
from math import gcd, isqrt

# Product of all primes up to 2000, and those primes for extraction.
_PRIMORIAL = 0x60c38376397599395ea32af36cd6de39fee5b5a27f46514d5c4f5f08562b66e8fdf5c2299b5bb6d7e5b82a2f01f3a76880d66bc450832f1020f8604a7416dbee83e5bee248d5c6009114a7e78384e809118a1af9bd82012fc44e0a39f326d66c2516e0f6b8927028db6417f37a34fd9dd7541ee3e6bc147b92d9b50eb882de04f48c83259c8cdaaf6652b604c472ec8869a00f91e448773f822375b703790a8d389885fddd840a6397a003b4ba0aac3d3b94e73cf4d2f2b23e0f30dd22af600a58e2f7406e2b63ef94cdb4f3a7ea312d073ea21accaf53545a71f3694984d2fd8fc5e6e58e51fa57e142f0a56e8c2e0f5998ae44d5f8cc4f958330bc6e3541549198a13f7234b0b73956e42283eeee4037b74c28713c5e11603d027e52046b80a9dac46564accbba7b36ef006002bc4c5527a994fba2b0d5e17f62ad9149b50e0cd7e96058f19c2fc377d1ac6fece3bf1a2ea3e8b244b728edc5255c866e
_SMALL = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997, 1009, 1013, 1019, 1021,
    1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069, 1087, 1091, 1093,
    1097, 1103, 1109, 1117, 1123, 1129, 1151, 1153, 1163, 1171, 1181,
    1187, 1193, 1201, 1213, 1217, 1223, 1229, 1231, 1237, 1249, 1259,
    1277, 1279, 1283, 1289, 1291, 1297, 1301, 1303, 1307, 1319, 1321,
    1327, 1361, 1367, 1373, 1381, 1399, 1409, 1423, 1427, 1429, 1433,
    1439, 1447, 1451, 1453, 1459, 1471, 1481, 1483, 1487, 1489, 1493,
    1499, 1511, 1523, 1531, 1543, 1549, 1553, 1559, 1567, 1571, 1579,
    1583, 1597, 1601, 1607, 1609, 1613, 1619, 1621, 1627, 1637, 1657,
    1663, 1667, 1669, 1693, 1697, 1699, 1709, 1721, 1723, 1733, 1741,
    1747, 1753, 1759, 1777, 1783, 1787, 1789, 1801, 1811, 1823, 1831,
    1847, 1861, 1867, 1871, 1873, 1877, 1879, 1889, 1901, 1907, 1913,
    1931, 1933, 1949, 1951, 1973, 1979, 1987, 1993, 1997, 1999,
)


def _is_prime(n):
    # n is odd, > 2000, and free of prime factors up to 2000.
    # Deterministic bases by size tier (Sorenson-Webster bounds for the
    # first prime bases; Sinclair's seven bases below 2^64).
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


# Pollard p-1 stage exponents: each entry is (Brent window checkpoint,
# ratio of successive smooth exponents prod p^floor(log_p B) for
# B = 500, 2000, 8000, 20000), applied cumulatively to base 2.
_PM1 = (
    (256, 0xd474c2d4b7330cfeb00f3a1574d81ab823102ec91693c48d9845eb359c0da8609477df49598d1d838c8bb315a5add55bb193f4f790e6ec892e4779986fefd0b8ce5273a38952ee050f1dc5dda487cf80484dd0af21644a26fd100),
    (1024, 0x325dbc8b7909c0934a4779bdb0a89c99145a8fb9f02de93ca940d2e0d78538b062804ff2fa8589dc0651494967e4f5d968ffcac6e0f568c024038298da975ad09dfdb97f615621dcca5969926396eb6033a3240e0a584fc3ab456edd93c4c3ee8531e4b9000840c6b329c97f3875643570be44d3b1d9381fb346d0b1dc052e14a9fe7d5983da45a72cd6e5f81929c3050f2ebde229b2c5e3758e7eee978335fc515a31a8ffa4b9d7bf9913b6df110f3cacb60082e0f01b3e500d04b0740c220fc79cf91a7cfb04face1137a76e892b9b1b8582585f12f6450fef60469665eb1ffcb05e5bd51d57ede8fbb7cde0fd7d558af74cee2b055cd9b297e08648dc298b97b51d916d72ba7e1725cb87214),
    (4096, 0x3916eb67ad9fea339489410623391ec3b1772cd63577a4ff9c84ba9bdff6c8e0a6aa2d9f1e762d42c777a9422f6c4b51b96e9b964a10ae2b8acb93da517dcab2f05d41d21d0edadcf1774dc57334be2a80e498b3a86c92949d2b20b0ab619f7a863310d112ec05656fd0ec9818f75bd9159066012ec9110f5c7a0d8e3d3f22add5af2713eaa921a9278b1f1a12ea745b60929d7d3926a4cf86e5e3c4a0647e3c896d7640013f4cc043cf5652e5e2c8a0a7d81b63a53ca9aa8606336660539522517ccf0a99b372c6282d0f15d7f7fe6450aee3727dd512b5b3005455e0a1bd97d10ca8d6248407ab55f95909b07a126f8684b6b5067c525b76328675a8d16dd9c8cda2c4311c5d01606814589e9481b972d3600655f585eacb348bc928f629d40c8ff152ce64ba7abddf33096d5f35826b56a40a900251ada82382ec0752fc318b4db466f27342be74fff6827b5a608e4f278cb1a1bb9ec571f45ca0758e5073f30ac98c1577c13772bea8672005850b6006ed1a869095ddc4152621e59aa2f8566323823d4951c40520a130ca4982f8501fc4c7d58cab130dc31166f0cb1369cd58926f9e8348f664c017f012b7e334abe905769b03be2037515e0a650d00b28da4477d4e913372e68714fdd875922fb3f7828d3d8b6a0a30b1d3ee902c7f693f5e8b221486f758da419318b4daa3e0a2916fb3b33f209978e7a374ab080b88e00136f5f31af3090a52a3b5f99942ccffb6fadfd72f206a1474a8338fa3385d01d9f52c2c2d11758edff9c904e8674bba90c552c65bc0e21cd3757aaa7e4a151f6010535e6bea9c9df38f2e39762ef2045075426a16d46152226368081e7bc8a4932b8b40105a8e0f0feec53137b98cba38a9d2d3daad931ef4175c9f4f362d343143a7cfc7421e08f0b052f23d074e1e68957a9cc83f6c70f97233c4d95ab91330b2c60127629590ed29e7e9c4074eed83c1d9e9b76b174cfcf6439db077017988d34881816e70279e69ff7c4995b850298380736103db39b214420c989a4d85ef4623576f06f8b1012513611d496c3112dd7dde930d3e710a25b0dc1efee5044099da23040966609e16d14d55d2152ee0429bef62129a642e95cb81f4e1f979b78b2cbc57735014562b9bb7afe2685d009fc07cacbb1819d4d0caea3596ce53a1f7d2c51d220763bf7e6d85634eab75873c8fea500f50f48495f0e7a62f1369849bf6a7e1e2a317aa29a014e9f92286ba79ed6505ea0fdd7535076a164c291e7850113facf571d5091c75fc6dd1dfb60f6e67e5087447c1a7051cdc7a362b7c539ba85e963351b0033277701d1d1e164cbc5298fedddd3a8681cdda74f3b9d3b1ea37f0c8599fc7968c646944f0cb3024c20be89b281c4543cb3ecad1594ccb528b41686918ebf6d538eba1e0c80a45ebcd78726e1c7530a9deb4ebeaf683cd094e3030e1ed41c0d67e028d82a79be11e94a90fe8e5e3f43d73e6e9ece621ff8e9ff6fac7ec85cf5d1bbda10042a17cc1ec868bb6902034),
    (16384, 0x1bb5d1ceecd217bb386fcbcce12a9c641c81ac9e2190e026fec26d251682c0066cb82bdd274541a0ef27aaa0c8f6e8ce8b5dbc995edd10d75374a226d94ab9574359512721f063b6e5a60951f34951df0e1ad746a058f587b00a71f9bf4c97b97256aa9f141d1850b9098bd58319fffccb55d0daf3ce3d536074a56dbc202e15f892547505d7edd7e0c18f6154dceb68df813e9343d3ec5d81ad9b24e7f9b35b7d9afbc54673e67f38e628ced99ce912a324c5b24947404dea8d126712722cb3866bec3fa3c795ad37ba5e1deb4fca6cbcce44b768150c376a9873c457637372f29f63cffd962ee2315e275bf27c3853baec9d23cb7744adb167d9a615d5bfcacc0cb8e68d49841a4263496489633807b6b0ad3a011003e4558a554c6e0b7d97deaf3d5b678ce582eebcdae7c508aa14915c22a5b42c715ea995e039ff994186e2b651f3fcc850e43d1ef63fa823a29750711b1665e7a3d672602dc9d6c315e582f4755c9ed7edcc21ec6fe552703fffb1f83ac2b6bfbe54100231d3cae9aabf7d11d1dce98c8d6d4f9baa8abea28b9b5cd129add0daef0f18feb5b9c07ff0c6305f3de87f169c2005b2649ceef0c42fcac808e700e9c7f3d3568333f2c4183537efdeb8e5cf6ff6d07a050857302777e4d5ddc2d877fd064ec2519330a64183c675d39787fe4a8ef60010d5c0eed4b7a6417d09b03b6dceb2c156167b3e64f3489848cea01046180b8e02d1d2398c0dccc5c140ea6d06efabaf5a6b93c26d6a6ae7de0444787698cd1c44c0fd6fabe5d536f6319601c9b45c28bd60653133a5db8418ccbadc3ef3c459b1a54ee83e65c02575bd680fcbe87a75348f4ab27c126254a04296f5099c591e13b206c136a6ed0b98ee08f4ca38150284826a1c495e3eea46aaa4628f8fefcc3c84a00ff7598fa87f20d210c1f3a09a2bd553e8cba953dddc3081c1b649f6dbaecf13bcae442c74c1558c125ef1f1f6cd3a09cfaf37d8868e425952a6f1a29301c4444dcf81f1df0df1bb18c01c1b9a3e7220933aa874a307831a22fa202ed6384a8560c6e597f3bce705747f126ee99692319d7c02a21615fce1c8898e6085dad3072c6d494f7eff77603b3062a0d29c437a1f6aa834b14bc4a984d6899117db2fe1000d3cced0ce5b16f0eccae72be157846070d07858ad5ec0fa708e304f5846a769588fcd3bf73fe04252be8a863d44fedd0535e700c2437545d2d045cd389e55ce023c8adf6f0aa90a6bafe7dd41051003800c15e68bfd8e400c0a4b3dabcc76f5bf2b39e7e5482df3dd2173871931ac07817ceaeb2d99fd8ff92cbc40e11637448345bf355fbbd4bf88c2cd5fab58f67255dc0239807667b46187e694b77494c5719feb07b4d0a401077d97f606abbbc63746b4d501fa7168af05af9e97625b21992f92b4f286c5e4ecab740f4379767c16659084999dbaafca50306fd7d325a23160ccfcc0f28d18970ae0d471c71715a27bea71bcc7e77c98b80e9fd08c6e6c856a16222e5ce7e41c3696f2475e691423299dd5f55e2c94f1f51a073c04261fe8f7542330a912f37248b56a203f1865a8ba67d35eab67bcb6e11793eb1e996cde07075b29fae089889b45ec0554b8d009569cfad00a111b9a735ab65d0d200e0541993a752e36258fd7eaf5dbe0338d2844e12231cc4df81bbda9aec9d90bcfb31caae1392bd4493cf5dc5f510d59789ca20cb07f867a1619dee85372500f43baad6cebe3043f7228629a00f955cc67823d3b92dfa20426a32a143d82a80d65e87df9fc814fc7db94962eaa41aef984aada490397f2bb010e0cafe6ac9422728eb7937184ca997bb5429e029c34b11e36893e8bde376aaecfb3d85b21d5e65089338668931fc46e275b88b7c05840c04c545feb5e7848ad75b6bd77866b0f0faf9dabd97b1f7d0f42cdce697bb7e16e9ccf12921a11ddbb7ab3971d70b5a465e86cb0c815183787235a2faa4a66c8dcba5c0753852edd3dd3d8e5cc8b474996cb36b2d0e6c3f2ad36f00638537698a1d34b8a8b02c0cf068c2dc4c703a59791d9ba801ffaf7c99148c396e8d86ff9958c68e736bc9f904b13fe40ce224a94af238af149baf6d76a225017a6f3d9ac1e0fa2c28926742249a3a2d25d7d1a0bf09cd5261e956a25809126f546fa7a50b9f2f3bf00c235a6cdc745da71bbbd820ae7eaf6cb72392bb0e3fd467eb3fd34e89127eb85f2df73a97d06ae3a4731b5aca40670fd9c719f2e494bd0e0ea1e99d71320bd8208e46ea9fa0da3bbff71943b3394c09f9caa8d96ba29f1bb026be77f161b24ea7f2ac662e286256de0bb70f7ce5728f7551b5272dd6892ebcd9f9fc9f1b00c81b35c03642fdd9db0be69c13ce895332242245457d9555b0570000a7b71a502541e563d14de6686a1b188cac9979a1e4198d382c74a54354a194ebf7eb69c32133fd5783db1f07d675accbd38700bd8b047c39a16a745a1e01dba1015520f5855b0884442cc243a177dc9a3fbeb3843cb029c57f36410ffff99f09be2e0b712df3bd547242ed6e631faa6f6a5eefed54f3a008e36916edcb83bc7acb609fe7cdb382e2765c91a29f0568cc2d38dce0641451dfe81424aeab957a2a08a95174b0306556bd1ed30531061603055c2fcb54e5667dbd88c548d60edf2f4043ad69daa7a21a75d4499257d52a7a43bcc099b9aa52c8bd186304cadcefcdf7897da24e8bed7d8e36686cac1d4be48940033a7ff0cbee32bcd8b53902d05919503cc7d44a1fc40ca4279ae402c0db786757e832f03b5966c4384063759524c338b15b3b37bbee5be7c0b3a45ce186edd626f903d96b8c5acd6c828853d3a29459fcab0ff53eb91cf9632af1747c5345e68ebd5554030b3b8caf95faa753a929a495c6e1371751a15cc8139924e025774d3e6b7198f7902f936e4cb6336079a1768c476403f9730fb58793630a4ed6056a6a5537d051a5119649ad2c7f6df646c5d1fce23089f48dd725d9352de94478ae53d6eca33490189398e1b71f9b01fb61f08ef7f3cd9826d1f49b8ff9f3b0e402345ebcb4),
)


def _rho(n):
    # Pollard-Brent: one proper divisor of composite n. Batched gcd every
    # 128 scan steps; replay the batch when it overshoots to gcd == n;
    # retry with the next polynomial constant if a walk degenerates.
    # At the _PM1 checkpoints a staged Pollard p-1 attempt runs first:
    # a smooth p-1 factor falls out of one C-speed pow instead of the
    # rest of the rho walk. A p-1 gcd of n (both factors smooth) just
    # disables later stages and leaves the walk to finish.
    c = 1
    y = 2
    while True:
        r = 1
        g = 1
        a = 2
        stage = 0
        while g == 1:
            while stage < 4 and r >= _PM1[stage][0]:
                a = pow(a, _PM1[stage][1], n)
                stage += 1
                g = gcd(a - 1, n)
                if g > 1:
                    break
            if 1 < g < n:
                return g
            if g == n:
                g = 1
                stage = 4
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = 128 if r - k > 128 else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        y = 2


def factor(n):
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                g //= p
                if g == 1:
                    break
        if n == 1:
            return out
    # Remaining n has no prime factor <= 2000, so n <= 2000^2 means prime.
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if m <= 4000000 or _is_prime(m):
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, factor(x)))
            cache[x] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    out_path = os.path.join(out_dir, out_name)
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(lines) + "\n").encode())
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
