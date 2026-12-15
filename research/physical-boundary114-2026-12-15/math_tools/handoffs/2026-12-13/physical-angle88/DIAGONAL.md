# 两套正热谱的低能阈值

使用 [THRESHOLD](THRESHOLD.md) 的输入，假定 \(0<\lambda=\lambda_*<\infty\)。
用 \(u=t+x,\ v=x-t\) 原单位，\(D(s;V,y,z)\) 表示 \(u\) 时间长
\(s\) 的 [斜正热迹](../physical-shift87/SECOND.md)，扣同一四体积项。
写
\[
       D(s;\mathbf X)=e^{s B_D(\mathbf X)}\sum_i e^{-s E^D_i(\mathbf X)},
       \qquad \mathbf X=(V,y,z).
\]
在每个固定 \(R\le V,y,z\le CR\) 上一致有
\[
 \begin{split}
   |B_D|+E^D_{k_0}&=O_C(e^{-cR}),\\
   E^D_{k_0+1}&=\lambda_D+O_C(\log R/R),
       \qquad \boxed{\lambda/2\le\lambda_D\le\lambda}.
 \end{split}                                                     \tag{D1}
\]
所以低端项数相同。若改用单位长度的斜轴，能量要乘 \(\sqrt2\)。
本页没有假定全旋转协变，也没有证明 \(\lambda_D=\lambda/\sqrt2\)。

## 一　同一 \(D\) 落在两个普通迹之间

令 \(s=V/(2q)\)，\(q\) 任意正整数。[AUDIT §1](AUDIT.md)
取 \(x=V/2,\ p=1,\ t=s,\ h=0\)，和
[SECOND (7)](../physical-shift87/SECOND.md) 给
\[
        Z(s;V/2,y,z)\ \le\ D(s;V,y,z)\
                      \le Z(s/2;V,y,z).                          \tag{D2}
\]
左边恰是 \(D\) 在角 \(-1/(2q)\) 的带缝迹，包括 \(q=1\)
时的等价角 \(1/2\)。右边来自普通时间长 \(s/2\) 的酉缝。
左端净角并未置零，只在取上界时去掉了它。

可以将 \(q_0\) 取为任意足够大的固定六的倍数，
令 \(s_*=V/(2q_0)\)。两端普通空间都在 \([R/2,CR]\)。
据 [RATES (R1)](RATES.md) 及其低端展开，
在 \(s\le 3s_*\) 时普通低端与 \(k_0\) 相差 \(O_C(e^{-c_1 R})\)，
\(c_1>0\) 可先于 \(q_0\) 固定。
取 \(q_0\) 使 \(3\lambda s_*<c_1R/2\)。
由于 \(q_0/j\) 对 \(j=1,2,3\) 为正整数，
在 \(s=j s_*\) 上可用 (D2)。普通高端以
[THRESHOLD (T1)](THRESHOLD.md) 和 \(A\log R\) 的短迹上端支付，得到
\[
    |D(j s_*;\mathbf X)-k_0|\le C'R^J e^{-\lambda s_*/2}
                                   \quad(j=1,2,3) .
\]
记右端为 \(\eta\)。用 [RESIDUES §1](RESIDUES.md)
三个矩的前半段结论，对 \(w_i=\exp[s_*(B_D-E_i^D)]\) 有
\[
       \max_{i\le k_0}|w_i-1|\le\sqrt{8\eta},\qquad
       \sum_{i>k_0} w_i\le16\eta .
\]
这给出 (D1) 第一行以及
\(d_D(\mathbf X)=E^D_{k_0+1}(\mathbf X)\ge\lambda/2-O_C(\log R/R)\)。
这一步只需正整数重数，斜首指数允许取负。

另令 \(s'=s_*/8\)。在此时长，(D2) 的左端至少为
\[
          k_0+c' R^{-J'}e^{-\lambda s'} .
\]
斜侧低端偏差为 \(O(\sqrt\eta)\)，小于上式超出 \(k_0\) 部分的一半。
用 (D2) 的右端取斜短迹，时长可选
\(s_0=V/(2\lfloor V/(2A\log R)\rfloor)\in[A\log R,2A\log R]\)，
其中 \(A\) 使 \(s_0/2\) 上的普通迹有界。
于是 \(e^{-(s'-s_0)d_D}\ge c''R^{-J'}e^{-\lambda s'}\)，
得到 \(d_D\le\lambda+O_C(\log R/R)\)。

## 二　变动一根未参与斜切的空间边

要把上述区间缩成一个极限，需注意 \(y,z\) 作时间时，
空间含斜周期，没有对它预设 [UNIFORM (U3)](UNIFORM.md)。
以下用三个较短的时间先估其尾和，再比较半时和整时。

给定 \(D_0\ge2\)，对 \(\mathbf X\in[R,D_0R]^3\)，取 \(s=\delta R\)。
先固定整数 \(N=12\)，容许一根边再缩至 \(R/(2N)\)。
由第一节在这个较大的长宽比紧集上的结果，可固定充分小的 \(\delta>0\)，
使前 \(k_0\) 个斜权在 \(s\) 上的和与 \(k_0\) 相差
\(O(e^{-3\lambda s})\)。由同节下端及对数短迹上端，全部这些形状均有
\[
        |D(s;\mathbf X)-k_0|\le C e^{-\lambda s/3}.
\]

现在 \(u\) 表示一根要改动的边，取 \(u\in[R,D_0R]\)。
若它是 \(V\)，直接沿另一根斜轴取正时间。
若它是 \(y,z\)，在有限格上沿这一普通轴取时间，
正交截面包含两个斜周期，仍是完整 Gauss 正转移。
在 \(u/(2N)\) 作一步，所得热权记为 \(w_i\)，已经扣同一四体积项。
一、二、三次幂和均在上述边长范围内。
可直接沿格距细化取这些热权的极限，所需各次正时长的尾部由更短时长有界迹控制。
例如取 \(u/(4N)\) 的有界迹，即可按 \(\sum i^{-2}\) 控制一步后的尾部。
所用坐标比例可先在共同合格网格上逼近。

由三个矩的估计，\(\sum_{i>k_0}w_i\le C'e^{-\lambda s/3}\)。
所以在 \(u/2,u\) 上，尾部都是 \(O(e^{-4\lambda s})\)。
外推到另一根 \(u'\in[R,D_0 R]\) 时若 \(u'\) 更短，
则将起始步长统一取 \(\min(u,u')/(2N)\)，同一论证仍给全部三处尾界。
以 \(w_i\) 的相应正实幂表示 \(u/2\) 热权，
照 [THRESHOLD §1](THRESHOLD.md) 用半时和整时两次估计及
在一处的二阶 Taylor 余项，得到
\[
 H_D(s;\mathbf Y)\le C''[H_D(s;\mathbf X)+e^{-3\lambda s}],
 \qquad H_D=\sum_{i>k_0}e^{-sE_i^D} ,
\]
只改一根边，其他边保持不变。两次计数中的 \(k_0\) 相同，
前一次靠三矩控制了改边方向的尾部，后一次靠近一权重的方差控制误差。

三轴各作一次，再按 [THRESHOLD §2](THRESHOLD.md) 用 \(A\log R\)
时长的有界短迹，得
\[
       |d_D(\mathbf Y)-d_D(\mathbf X)|=O_{D_0}(\log R/R).
\]
这里已知 \(d_D\le\lambda+o(1)\)，无需截断。
沿相邻倍距求和并比较任意两条射线，即得 (D1)。
