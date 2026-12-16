# 固定 \(\rho<3\) 的短证明路径

若只需立方盒上一个固定幂次的结论，可以跳过增长阶数的插值、短素数窗口与所有对数指数的优化。沿用[主式的共同输入](README.md)，令空间边长为 1 且 \(L=\log m\)。在任意固定
\[
  B>0,\qquad 0\le\rho<3,\qquad 0<c<3-\rho
\]
下假设 \(\mathscr Z(1/m)\le m^B\)，另假设 \(M_{1/m}\le m^\rho\)，其中 \(M\) 只计非零动量。于是充分大的 \(m\) 上
\[
       E_*\le c mL\quad\Longrightarrow\quad \mathbf n_*=0 .       \tag{29}
\]

## 一、只用一个素数时刻的有效动量数

令 \(\alpha=(c+3-\rho)/2\)，取固定 \(T>2\) 使 \(T(\alpha-c)>5+\rho+\alpha\)。按[第 89 轮的初等素数下端](../physical-seed89/LINEAR.md)选素数
\[
               m/(16T)\le q\le m/T,\qquad t=1/q .
\]
若有目标非零动量，\(M_t\ge m^{-16Tc}\)。按 [SPREAD (19)](SPREAD.md) 的素数时刻部分取 \(J>32Tc+4\)，有
\[
                      \sum_{v\ne0}\nu_t(v)^2
                          \ll M_t^2 L^{63}/m^3 .
\]
在 \(E\le\alpha mL\) 的窗里，非零动量的真编号数至多 \(m^{\rho+\alpha}\)，窗外在 \(t\) 的非零热权至多
\[
              m^{\rho-(mt-1)\alpha}
                   \le m^{-5}m^{-mt c}\le m^{-5} M_t .
\]
对窗内的不同动量使用 Cauchy，得到
\[
         (1-m^{-5})^2 M_t^2
           \ll m^{\rho+\alpha-3}L^{63}M_t^2 .
\]
因 \(\rho+\alpha<3\)，这与 \(M_t>0\) 矛盾。

## 二、复核时可以删掉哪些输入

(29) 只用 [MOMENTS (P1)](MOMENTS.md) 在固定幂次热迹和固定倍数能窗上的结论。对每个小素数 \(p\asymp m/L^{14}\) 及其每一压缩盒，只需按 [BOX 第一、二节](BOX.md) 搬运标记，再按 [SPREAD 第一节](SPREAD.md) 在新盒直接使用 (P1)。新盒长径比均趋无穷，实际压缩后的谱尾仅求 \(m^{-J'}\)，其中 \(J'\) 固定。随后使用 [SQUARE](SQUARE.md) 的 (10)–(12)、(13) 第二步与 [SHEARS](SHEARS.md) 的 (17) 和六个像，按 SPREAD 第二节合并即可。此处不依赖 BOX 的 (8)、SPREAD 第三节或 [RECT](RECT.md) 的短素数选取。

证明 (29) 时若 (19) 的对数损失为其他固定幂，论证也成立。与这一论证直接相关的条件是 \(\rho+\alpha<3\)。
