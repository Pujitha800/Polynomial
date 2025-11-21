import org.json.JSONObject;
import org.json.JSONException;

import java.io.*;
import java.math.BigInteger;
import java.util.*;

public class SolvePolynomial {

    // Simple rational number with BigInteger numerator/denominator
    static final class Fraction {
        BigInteger num;
        BigInteger den; // always > 0

        Fraction(BigInteger n, BigInteger d) {
            if (d.signum() == 0) throw new ArithmeticException("Zero denominator");
            if (d.signum() < 0) { n = n.negate(); d = d.negate(); }
            BigInteger g = n.gcd(d);
            if (!g.equals(BigInteger.ONE)) {
                n = n.divide(g);
                d = d.divide(g);
            }
            this.num = n;
            this.den = d;
        }

        Fraction(long v) { this(BigInteger.valueOf(v), BigInteger.ONE); }
        Fraction(BigInteger v) { this(v, BigInteger.ONE); }
        Fraction add(Fraction o) {
            BigInteger n = num.multiply(o.den).add(o.num.multiply(den));
            BigInteger d = den.multiply(o.den);
            return new Fraction(n, d);
        }
        Fraction sub(Fraction o) {
            BigInteger n = num.multiply(o.den).subtract(o.num.multiply(den));
            BigInteger d = den.multiply(o.den);
            return new Fraction(n, d);
        }
        Fraction mul(Fraction o) {
            return new Fraction(num.multiply(o.num), den.multiply(o.den));
        }
        Fraction div(Fraction o) {
            if (o.num.signum() == 0) throw new ArithmeticException("Divide by zero fraction");
            return new Fraction(num.multiply(o.den), den.multiply(o.num));
        }
        Fraction neg() { return new Fraction(num.negate(), den); }

        boolean isZero() { return num.signum() == 0; }

        @Override
        public String toString() {
            if (den.equals(BigInteger.ONE)) return num.toString();
            return num + "/" + den;
        }
    }

    // Read all stdin into a string
    static String readAllStdin() throws IOException {
        ByteArrayOutputStream baos = new ByteArrayOutputStream();
        byte[] buf = new byte[8192];
        int r;
        while ((r = System.in.read(buf)) != -1) {
            baos.write(buf, 0, r);
        }
        return baos.toString("UTF-8");
    }

    public static void main(String[] args) throws Exception {
        String jsonText = readAllStdin().trim();
        if (jsonText.isEmpty()) {
            System.err.println("No input provided.");
            return;
        }

        JSONObject root;
        try {
            root = new JSONObject(jsonText);
        } catch (JSONException e) {
            System.err.println("Failed to parse JSON input: " + e.getMessage());
            return;
        }

        if (!root.has("keys")) {
            System.err.println("JSON must contain 'keys' object.");
            return;
        }
        JSONObject keys = root.getJSONObject("keys");
        int n = keys.getInt("n");
        int k = keys.getInt("k");

        if (k < 1) {
            System.err.println("k must be >= 1");
            return;
        }

        // Collect points list of size at least k. We'll take first k keys sorted numerically
        // JSON keys like "1","2"... but might be arbitrary numbers; we gather available numeric keys except "keys"
        TreeMap<Integer, JSONObject> entries = new TreeMap<>();
        Iterator<String> it = root.keys();
        while (it.hasNext()) {
            String key = it.next();
            if (key.equals("keys")) continue;
            try {
                int idx = Integer.parseInt(key);
                JSONObject obj = root.getJSONObject(key);
                entries.put(idx, obj);
            } catch (NumberFormatException | JSONException ex) {
                // ignore non-numeric keys or invalid entries
            }
        }

        if (entries.size() < k) {
            System.err.printf("Not enough points found: need k=%d, found %d\n", k, entries.size());
            return;
        }

        // Take first k entries by numerical order
        List<BigInteger> xs = new ArrayList<>();
        List<BigInteger> ys = new ArrayList<>();
        int taken = 0;
        for (Map.Entry<Integer, JSONObject> en : entries.entrySet()) {
            if (taken >= k) break;
            JSONObject pt = en.getValue();
            String baseStr = pt.getString("base");
            String valStr = pt.getString("value").trim();
            int base = Integer.parseInt(baseStr);
            // BigInteger supports radix up to 36 and accepts lower/upper case letters
            BigInteger y = new BigInteger(valStr, base);
            BigInteger x = BigInteger.valueOf(en.getKey());
            xs.add(x);
            ys.add(y);
            taken++;
        }

        int m = k - 1; // degree
        // Build matrix A (k x k) with A[i][j] = x_i^j (j from 0..m)
        Fraction[][] A = new Fraction[k][k];
        Fraction[] B = new Fraction[k];
        for (int i = 0; i < k; ++i) {
            BigInteger xi = xs.get(i);
            BigInteger pow = BigInteger.ONE;
            for (int j = 0; j <= m; ++j) {
                A[i][j] = new Fraction(pow);
                pow = pow.multiply(xi);
            }
            B[i] = new Fraction(ys.get(i));
        }

        // Solve linear system A * coeffs = B using Gauss-Jordan elimination (fractions)
        Fraction[] coeffs = gaussianSolve(A, B);

        if (coeffs == null) {
            System.err.println("Linear system solve failed (singular matrix?)");
            return;
        }

        // Output coefficients a0..am
        System.out.println("Polynomial coefficients (a0 .. a" + m + "):");
        for (int j = 0; j <= m; ++j) {
            System.out.printf("a%d = %s\n", j, coeffs[j].toString());
        }

        // P(0) is a0
        System.out.println();
        System.out.println("P(0) = " + coeffs[0].toString());
    }

    static Fraction[] gaussianSolve(Fraction[][] Aorig, Fraction[] Borig) {
        // make deep copy
        int n = Aorig.length;
        Fraction[][] A = new Fraction[n][n];
        Fraction[] B = new Fraction[n];
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                A[i][j] = Aorig[i][j];
            }
            B[i] = Borig[i];
        }

        int row = 0;
        for (int col = 0; col < n && row < n; ++col) {
            // find pivot at or below row with non-zero A[pivot][col]
            int sel = -1;
            for (int i = row; i < n; ++i) {
                if (!A[i][col].isZero()) { sel = i; break; }
            }
            if (sel == -1) continue; // no pivot this column
            // swap sel and row
            if (sel != row) {
                Fraction[] tmp = A[sel]; A[sel] = A[row]; A[row] = tmp;
                Fraction tb = B[sel]; B[sel] = B[row]; B[row] = tb;
            }
            // normalize pivot row (make A[row][col] == 1)
            Fraction pivot = A[row][col];
            for (int j = col; j < n; ++j) A[row][j] = A[row][j].div(pivot);
            B[row] = B[row].div(pivot);

            // eliminate other rows
            for (int i = 0; i < n; ++i) {
                if (i == row) continue;
                Fraction factor = A[i][col];
                if (factor.isZero()) continue;
                for (int j = col; j < n; ++j) {
                    A[i][j] = A[i][j].sub(A[row][j].mul(factor));
                }
                B[i] = B[i].sub(B[row].mul(factor));
            }
            row++;
        }

        // Check for consistency and construct solution (if full rank)
        // After elimination we expect diagonal ones for pivot columns.
        Fraction[] x = new Fraction[n];
        // Try to detect each variable's value: find column j that has 1 in some row and zeros elsewhere.
        boolean[] assigned = new boolean[n];
        for (int i = 0; i < n; ++i) {
            // find pivot column in row i
            int pivotCol = -1;
            for (int j = 0; j < n; ++j) {
                if (!A[i][j].isZero()) {
                    pivotCol = j;
                    break;
                }
            }
            if (pivotCol == -1) {
                // row of zeros: check B[i] == 0
                if (!B[i].isZero()) return null; // inconsistent
            } else {
                // row should have A[i][pivotCol] == 1 and other entries zero
                // But we performed elimination, so expect that.
                x[pivotCol] = B[i];
                assigned[pivotCol] = true;
            }
        }
        // Check all assigned
        for (int j = 0; j < n; ++j) {
            if (!assigned[j]) {
                // free variable (underdetermined)
                // set to zero
                x[j] = new Fraction(BigInteger.ZERO, BigInteger.ONE);
            }
        }
        return x;
    }
}
