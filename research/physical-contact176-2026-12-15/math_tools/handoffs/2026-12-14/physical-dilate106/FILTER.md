# 不预设首指数趋零，分离两只圆的首根

本页采用[同轮独立核验 §1、§4、§5](../physical-areaaudit106/README.md)。
设 \(X_nJ_n=O(1)\)，\(Y,Z,x>0\) 固定，
\[
  D_n= Z_n(4x;x,Y,Z)-Z_n(2x;2x,Y,Z),\qquad
  h_n=e^{d_n/31}K_n(1;4,8,32),\quad b_n=a_n(1,1,1).
\]
\(d_n\) 是时长 1 与 32 的对数迹差，\(h_n\asymp X_n,\ h_n=O(1+n)\)。
读 \(D_n\) 时也可先读同体积配分之比再乘一份普通配分。
若 \(D_n\to0\) 在整条尾上成立，独立核验 §4 已足够。
这里允许任意稀疏子列，不假设 \(b_n\) 渐近为零。

若没有严格初值，则存在 \(C\) 使所有充分晚的 \(n\) 满足
\[
      \log^+(1/D_n)\le
        C\min\{h_n^2\log(2h_n),\ b_n^{-1}\log^2(2h_n)\}.           \tag{39}
\]
首项是同轮核验 (H)。采用第 92 轮 [ROOF (R1)、§6](../../2026-12-13/physical-spectral92/ROOF.md)
全部输入时，任取
\(\sigma>3/\rho_*=\mathrm B(1/2,1/4)/\pi=1.669\ldots\)，有
\[
       \boxed{\quad
       \limsup_n\frac{\log^+(1/D_n)}{X_n^\sigma}=+\infty
                \ \Longrightarrow\ \inf_\xi\Delta_\xi>0 .
       \quad}                                                     \tag{40}
\]
分母可改为 \((n+1)^\sigma\)，\(D_n=0\) 取无穷。也可用
\(\log[Z_n(4x;x,Y,Z)/Z_n(2x;2x,Y,Z)]\) 替换 \(D_n\)。
这些上端全为精确总体量，未用抽样估计。
第 92 轮的有限重启最终在同表得到第 89 轮严格初值。

## 1　用正多项式而不列出全部低能编号

暂省 \(n\)。置
\[
   \alpha_i=e^{\lambda_i(1,1,1)},\quad
   \beta_i=e^{\lambda_i(2,2,2)/8},\quad
   \alpha=e^b,\quad B=e^{3b/4}.
\]
由同轮核验 §4–5，\(0<b\le C\)，\(\beta_i\le B<\alpha\)，
\(\sum_i\beta_i\le h+C\)。令 \(W\) 为单位立方上三个方向至少一根为奇的最低能量。
在 \(T\ge16\) 上有
\[
  \left|\sum_i\alpha_i^T-\sum_i\beta_i^T\right|
                \le C(h+C)\exp(CT-cW/T).                         \tag{41}
\]
这是三次真实半移同格换轴，见该稿 (J)–(K)，含全部非零转移根。
左边的两盒在时间为 \(T\) 和 \(T/8\) 时恰有相同的四体积。
**取整数 \(T\) 足够。** 不必外推某个有符号函数在无限长时间的值。

令 \({\sf T}_k\) 为第一类切比雪夫多项式，
\(k=\lceil C_0 b^{-1/2}\log(2h)\rceil\)，取
\[
           P(z)=(z/\alpha)^{16}
                 \left(\frac{{\sf T}_k(2z/B-1)}
                            {{\sf T}_k(2\alpha/B-1)}\right)^2 .
\]
在 \(0\le z\le B\) 上分子内的模不超过一。
\(\operatorname{arcosh}(2\alpha/B-1)=\operatorname{arcosh}(2e^{b/4}-1)\ge c\sqrt b\)，
故分母至少 \(e^{ck\sqrt b}/2\)。于是 \(P\) 在非负轴上非负，
\(P(\alpha)=1\)，
\[
                   \sum_i P(\beta_i)
          \le 4 e^{-2ck\sqrt b}\sum_i\beta_i\le 1/2 .
\]
首式用 \(\beta_i^{16}/\alpha^{16}\le\beta_i\)，
没有将一致的小上端乘无穷个编号。
按 \({\sf T}_{k+1}=2z{\sf T}_k-{\sf T}_{k-1}\)，代入 \(2z/B-1\)
后系数绝对和至多 \(7^{k}\)。因此 (41) 右边乘 \(7^{2k}\)，
并以 \(T=16+2k\) 上控，即不小于 \(1/2\)。
取对数得 \(W\le C b^{-1}\log^2(2h)\)。
由[同轮核验 (F)](../physical-areaaudit106/README.md)，一轴奇标记经真实分支搬到被测空间，
\(D_n\ge e^{-C'(1+W)}\)，完成 (39)。

## 2　从立方压强到热秩

固定 \(1.79<\rho<\rho_*\)，令 \(m=[2(h+C)]^{1/\rho}\)，必要时取一个更大固定倍数。
若无严格初值，(R1) 的逆否和[同轮核验 (I)](../physical-areaaudit106/README.md)
同一逐轴伸长给
\[
       m^\rho<K_n(1;m,m,m)\le(h+C)\exp[(m^3-1)b].
\]
故 \(b\ge c_\rho h^{-3/\rho}\)。\(h\) 有界时，改取一个充分大的固定 \(m\)，
得一致正下端。用任意 \(3/\rho<\sigma\) 吸收对数。
这给 (40)。若在所选子列上另有 \(h\to\infty\)，则其上只需对应上极限严格为正。
对 \((n+1)^\sigma\) 版本上极限严格为正已足够。
