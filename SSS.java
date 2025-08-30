import org.json.JSONObject;
import org.json.JSONException;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Paths;
import java.util.*;
import java.util.stream.Collectors;

/**
 * Reconstruct secret and detect wrong shares for Shamir-like shares given in JSON.
 *
 * Usage:
 *  - Provide JSON file path as first argument, or pipe JSON to stdin.
 */
public class SSS {

    // A simple Rational number class using BigInteger
    static class Rational {
        final BigInteger num;
        final BigInteger den; // always positive

        Rational(BigInteger n, BigInteger d) {
            if (d.signum() == 0) throw new ArithmeticException("Denominator zero");
            if (d.signum() < 0) { n = n.negate(); d = d.negate(); }
            BigInteger g = n.gcd(d);
            if (!g.equals(BigInteger.ONE)) { n = n.divide(g); d = d.divide(g); }
            this.num = n;
            this.den = d;
        }

        static Rational of(BigInteger n) { return new Rational(n, BigInteger.ONE); }
        static Rational zero() { return new Rational(BigInteger.ZERO, BigInteger.ONE); }

        Rational add(Rational o) {
            BigInteger n = this.num.multiply(o.den).add(o.num.multiply(this.den));
            BigInteger d = this.den.multiply(o.den);
            return new Rational(n, d);
        }
        Rational subtract(Rational o) {
            BigInteger n = this.num.multiply(o.den).subtract(o.num.multiply(this.den));
            BigInteger d = this.den.multiply(o.den);
            return new Rational(n, d);
        }
        Rational multiply(Rational o) {
            return new Rational(this.num.multiply(o.num), this.den.multiply(o.den));
        }
        Rational divide(Rational o) {
            if (o.num.equals(BigInteger.ZERO)) throw new ArithmeticException("Divide by zero");
            return new Rational(this.num.multiply(o.den), this.den.multiply(o.num));
        }

        boolean equalsBigInteger(BigInteger b) {
            return this.den.equals(BigInteger.ONE) && this.num.equals(b);
        }

        @Override
        public String toString() {
            if (den.equals(BigInteger.ONE)) return num.toString();
            return num.toString() + "/" + den.toString();
        }
    }

    static class Share {
        final BigInteger x;
        final BigInteger y;
        final String originalKey;
        Share(String key, BigInteger x, BigInteger y) {
            this.x = x; this.y = y; this.originalKey = key;
        }
        @Override
        public String toString() { return "Share(key=" + originalKey + ", x=" + x + ", y=" + y + ")"; }
    }

    // Lagrange interpolation to compute f(0) from k points (x_j, y_j)
    // f(0) = sum_j y_j * prod_{m != j} (0 - x_m) / (x_j - x_m)
    static Rational computeSecretFromKPoints(List<Share> pts) {
        Rational total = Rational.zero();
        int k = pts.size();
        for (int j = 0; j < k; ++j) {
            Rational numerator = Rational.of(pts.get(j).y); // y_j
            Rational prod = Rational.of(BigInteger.ONE);
            for (int m = 0; m < k; ++m) {
                if (m == j) continue;
                BigInteger xm = pts.get(m).x;
                BigInteger xj = pts.get(j).x;
                // factor = (0 - x_m) / (x_j - x_m)
                Rational factor = new Rational(xm.negate(), xj.subtract(xm));
                prod = prod.multiply(factor);
            }
            total = total.add(numerator.multiply(prod));
        }
        return total;
    }

    // Evaluate polynomial implicitly defined by basePoints (k points) at xEval using Lagrange
    static Rational evaluateAtX(List<Share> basePoints, BigInteger xEval) {
        Rational total = Rational.zero();
        int k = basePoints.size();
        for (int j = 0; j < k; ++j) {
            Rational yj = Rational.of(basePoints.get(j).y);
            Rational prod = Rational.of(BigInteger.ONE);
            BigInteger xj = basePoints.get(j).x;
            for (int m = 0; m < k; ++m) {
                if (m == j) continue;
                BigInteger xm = basePoints.get(m).x;
                // factor = (xEval - xm) / (xj - xm)
                Rational factor = new Rational(xEval.subtract(xm), xj.subtract(xm));
                prod = prod.multiply(factor);
            }
            total = total.add(yj.multiply(prod));
        }
        return total;
    }

    // Generate all combinations of indices [0..n-1] taken k at a time
    static List<int[]> combinations(int n, int k) {
        List<int[]> res = new ArrayList<>();
        int[] comb = new int[k];
        for (int i = 0; i < k; ++i) comb[i] = i;
        while (true) {
            res.add(comb.clone());
            int i = k - 1;
            while (i >= 0 && comb[i] == i + n - k) i--;
            if (i < 0) break;
            comb[i]++;
            for (int j = i + 1; j < k; ++j) comb[j] = comb[j - 1] + 1;
        }
        return res;
    }

    public static void main(String[] args) throws IOException, JSONException {
        String jsonText;
        if (args.length > 0) {
            jsonText = new String(Files.readAllBytes(Paths.get(args[0])));
        } else {
            // read from stdin
            jsonText = new String(System.in.readAllBytes());
        }

        JSONObject root = new JSONObject(jsonText);
        JSONObject keys = root.getJSONObject("keys");
        int n = keys.getInt("n");
        int k = keys.getInt("k");

        // parse shares
        List<Share> shares = new ArrayList<>();
        for (String key : root.keySet()) {
            if (key.equals("keys")) continue;
            JSONObject s = root.getJSONObject(key);
            int base = Integer.parseInt(s.getString("base"));
            String val = s.getString("value");
            BigInteger y = new BigInteger(val, base);
            BigInteger x = new BigInteger(key); // use the JSON key (e.g. "1","2","6") as x
            shares.add(new Share(key, x, y));
        }

        if (shares.size() != n) {
            System.err.println("Warning: provided share count (" + shares.size() + ") != n (" + n + "). Using provided shares count.");
            n = shares.size();
        }

        // Try all combinations of k shares
        List<int[]> combs = combinations(n, k);
        int bestAgree = -1;
        Rational bestSecret = null;
        List<Share> bestBase = null;
        Set<Integer> bestConsistentIndices = null;

        for (int[] comb : combs) {
            List<Share> basePts = Arrays.stream(comb).mapToObj(i -> shares.get(i)).collect(Collectors.toList());
            try {
                Rational secret = computeSecretFromKPoints(basePts);
                // Count how many shares agree by evaluating poly at each x
                Set<Integer> consistent = new HashSet<>();
                for (int i = 0; i < n; ++i) {
                    Share s = shares.get(i);
                    Rational predicted = evaluateAtX(basePts, s.x);
                    if (predicted.equalsBigInteger(s.y)) {
                        consistent.add(i);
                    }
                }
                if (consistent.size() > bestAgree) {
                    bestAgree = consistent.size();
                    bestSecret = secret;
                    bestBase = basePts;
                    bestConsistentIndices = consistent;
                }
            } catch (ArithmeticException ex) {
                // perhaps division by zero because duplicate x's; skip
            }
        }

        System.out.println("Input shares (" + n + "):");
        shares.forEach(System.out::println);
        System.out.println();

        if (bestSecret == null) {
            System.out.println("Failed to reconstruct a secret (no valid k-combination).");
            return;
        }

        System.out.println("Best candidate secret f(0): " + bestSecret.toString());
        if (bestSecret.den.equals(BigInteger.ONE)) {
            System.out.println("Secret as integer: " + bestSecret.num.toString());
        } else {
            System.out.println("Secret as rational: " + bestSecret.toString());
        }
        System.out.println("Number of shares consistent with this secret/polynomial: " + bestAgree + " / " + n);
        System.out.println();

        System.out.println("Consistent shares:");
        for (int idx : bestConsistentIndices) {
            System.out.println("  key=" + shares.get(idx).originalKey + " x=" + shares.get(idx).x + " y=" + shares.get(idx).y);
        }
        System.out.println();

        System.out.println("Detected bad (inconsistent) shares:");
        boolean anyBad = false;
        for (int i = 0; i < n; ++i) {
            if (!bestConsistentIndices.contains(i)) {
                anyBad = true;
                System.out.println("  key=" + shares.get(i).originalKey + " x=" + shares.get(i).x + " y=" + shares.get(i).y);
            }
        }
        if (!anyBad) {
            System.out.println("0");
        }
    }
}