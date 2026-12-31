# 优化试探权，确定四维盒门槛

令 \(\alpha=3/4\)，\(D=(0,1)^k,\ k=1,4\)。把 [DIFFUSION](DIFFUSION.md) 的待检验权 \(w\) 固定。这里改的是 (D39) 中与真实梯度相乘的试探。对 \(r\ge0\) 令
\[
 T_r=(-\alpha\Delta_D+r^2)^{-1}1,\qquad
 J(r)=\int_D T_r .
\]
下标 \(D\) 表示零 Dirichlet 边值。则
\[
 \boxed{\qquad
        \kappa J(r)\ge b_w\quad\Longrightarrow\quad
                 \gamma_*\ge r^2/L^2 .\qquad}                     \tag{D43}
\]
对于 \(\gamma_*\) 的变分式，这也是必要条件。实际取 \(r>0\) 时还需 (D34)、(D35) 或 [DIFFUSION §2](DIFFUSION.md) 所列的替代输入，才进入逐相结论。

确实，用 \(\alpha\langle\nabla f,\nabla g\rangle+r^2\langle f,g\rangle\) 作为内积，表示元 \(T_r\) 的范数平方为 \(J(r)\)。因此
\[
     \sup_{\chi\ne0}\frac{b_\chi^2}{\alpha e_\chi+r^2c_\chi}=J(r).
\]
\(T_r\ge0\) 可用其负部作测试得到，且由唯一性有各轴对称。对单位盒可先作内缩，再用非负对称光滑核卷积，给出允许的紧支撑近似。若 \(\kappa J(r)<b_w\)，由 Poincaré 下端 \(e_\chi\ge k\pi^2 c_\chi\)，则 \(\gamma_*\) 也严格低于 \(r^2/L^2\)。谱展开给 \(J(r)\) 在 \(r\ge0\) 连续、严格递减到零。

## 1　一根轴

\[
 T_r(x)=\frac1{r^2}\left(1-\frac{\cosh(r(x-1/2)/\sqrt\alpha)}
                                       {\cosh(r/(2\sqrt\alpha))}\right),
 \qquad J(r)=\frac{1-(2\sqrt\alpha/r)\tanh(r/(2\sqrt\alpha))}{r^2}.
\]
零点取极限 \(J(0)=1/(12\alpha)=1/9\)。因此取 \(w\equiv1\) 时只须 \(\kappa>9\)，取 \(w=x(1-x)\) 时只须 \(\kappa>3/2\)。若选 \(w=T_r\)，局部检验可统一用 \(\kappa=1\)。任意权的最佳下端可解一个严格单调的标量方程。

## 2　四维盒

若 \(w=r_{\partial}(1-r_{\partial})\)，其中 \(r_{\partial}\) 是距边界的距离，\(b_w=1/12\)。记 \({\cal T}=\langle1,(-\Delta_D)^{-1}1\rangle\)。正弦乘积归一基给
\[
 {\cal T}=\frac{8^4}{\pi^{10}}
   \sum_{n_1,\ldots,n_4\ \text{正奇}}
       \frac1{(n_1n_2n_3n_4)^2\sum_i n_i^2},
 \qquad
 \boxed{\quad 4.72070 < \frac{b_w}{J(0)}
                  =\frac{1}{16{\cal T}} <4.72076 .\quad}          \tag{D44}
\]
任一方向 \(n_i>N\) 的尾，用分母 \(\sum n_i^2\ge n_i^2\)，另三轴用 Parseval 的单位质量，故总尾至多 \(32/(3\pi^4 N^3)\)。[check.py](check.py) 在 \(N=99\) 对有序指标按置换重数求和，以整数下取整和逐项一单位误差、Machin 恒等式 \(\pi=16\arctan(1/5)-4\arctan(1/239)\) 及交错级数包住 \(\pi\)，给出 (D44)。不需数值求解偏微分方程。

例如只给 \(\kappa=5\)，取 \(\chi=(-\Delta_D)^{-1}1\) 的允许逼近。此时 \(b_\chi=e_\chi={\cal T}\)，且 \(c_\chi\le{\cal T}/(4\pi^2)\)。在 (D34)、(D35) 成立的条件下，已经得到
\[
              \Delta_\xi\ge\frac{2\pi}{L}
                  \sqrt{60{\cal T}-3/4}>\frac{1.32}{L}.
\]
仍可用 (D43) 的正 \(r\) 改进。上面优化的是所给平移平方和论证的位移试探，未证明 \(4.72076\) 是所有 Wilson 局部方法的最小门槛。
