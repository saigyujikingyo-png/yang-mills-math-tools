# 正剪切密度的有限窗最佳系数

## 1　同一固定方向

沿用 [MOMENT (M1)–(M6)](MOMENT.md)。节点为 $t_i\in[l,u]$，两两不同，$A=2\sum t_i$。对 $a\ge1$，设正谱有密度 $\rho(E)$，$\rho(E)/E^{a-1}$ 在正半线上非降，无额外原子。取
$$
 G_a=((t_i+t_j)^{-a})_{ij},\quad
 k_a=\mathbf1^*G_a^{-1}\mathbf1,\quad
 w_a(b)=\frac1{\Gamma(a)}\int_0^b E^{a-1}e^{-2l E}\,dE .
$$
只有已知节点出现在 $G_a$。真正的 $G$ 只出现在 $d(c)=c^*G c/C(2l)$，$\sum c_i=1$。$D_n$ 是所有这种 $d(c)$ 的最小值。记 $\Omega_b$ 为同缓冲 $2l$ 下的 $[0,b]$ 权重除以 $C(2l)$。

若
$$
                 k_a b^a\le\Gamma(a+1),                               \tag{E1}
$$
就有
$$
 \boxed{\quad \Omega_b\le k_a w_a(b)\,D_n
                 \le k_a w_a(b)\,d(c).\quad}                           \tag{E2}
$$
第一个系数在给定节点和上述整个密度类中最佳。**只需零截断一层**，不用寻找层的位置。特别地，真实剪切可取 $a=19/4$。(M7) 可加强为
$$
 \boxed{\quad
   \Omega_b\le\frac{(A b)^{19/4}}{\Gamma(23/4)}\,d(c)
   \quad\text{当}\quad (Ab)^{19/4}\le\Gamma(23/4).\quad}                 \tag{E3}
$$
$\Gamma(23/4)>78$。在所有 $a\ge1$ 上，忽略具体节点、只用 $A$ 时，分母 $\Gamma(a+1)$ 在 $A b\downarrow0$ 已不能一致加大。取单节点和 $\rho(E)=E^{a-1}$ 即逼近。密度类中取等不表示有某个真实 Wilson 群达到。

**证明 (E2)。** 写 $I_r=\int_r^\infty E^{a-1}|p(E)|^2 dE/\Gamma(a)$，$p(E)=\sum c_i e^{-t_i E}$。则 $I_0\ge1/k_a$。在同一指数空间里将 $p$ 右移 $v\ge0$，其范数平方至多 $I_0$，所以 $|p(v)|^2\le k_a I_0$。从而
$$
 I_r\ge I_0\left(1-\frac{k_a r^a}{\Gamma(a+1)}\right)
       \ge I_0[1-(r/b)^a],\qquad 0\le r\le b.
$$
而 $e^{-2l E}$ 递减，$w_a(r)\ge (r/b)^a w_a(b)$，故 $w_a(b)-w_a(r)\le k_a w_a(b) I_r$。每个 $r>b$ 的层对低窗贡献为零。按 $\rho(E)/E^{a-1}$ 的 Stieltjes 正测度积分得到 (E2)。取 $r=0$ 单层及 $c=G_a^{-1}\mathbf1/k_a$ 即为等号。

## 2　去掉求逆

对所有 $a\ge1$ 有
$$
                          k_a\le A^a .                                \tag{E4}
$$
若 $a$ 为整数，$G_1\succeq\mathbf1\mathbf1^*/A$ 的逐元整数幂和 Schur 乘积给出结论。任意实 $a>1$ 使用 [Kulikov 定理 1.1](https://arxiv.org/pdf/2203.12349#page=2)，这里给出规范的换算。

在右半平面以 $(z+\bar v)^{-a}$ 为再生核，取满足 $F(t_i)=1$ 的最小平方范数。正交投射到这 $n$ 根核即得最小值为 $k_a$。当 $a=1$，设 $B(z)=\prod_i(z-t_i)/(z+t_i)$，$F(z)=1-B(z)$ 在核包内且满足约束。由 $F(z)$ 在正实无穷的 $1/z$ 项等于 $A$，它的平方范数为 $A$。在半平面内 $|B|<1$，故 $F^a$ 用主支为单值解析，仍在各节点取 1。

令 $z=(1+\zeta)/(1-\zeta)$。通过核恒等式，$F$ 在圆盘中对应 $f(\zeta)=\sqrt2 F(z)/(1-\zeta)$，$F^a$ 对应 $f^a$。$f$ 的平方 Hardy 范数为 $A$，$f^a$ 的平方范数为
$$
 \frac{a-1}{\pi}\int_{\mathbb D}|f(\zeta)|^{2a}(1-|\zeta|^2)^{a-2}\,d^2\zeta .
$$
核为 $(1-\zeta\bar v)^{-a}$ 可逐个单项式积分检验。对 $f/\sqrt A$ 取 Kulikov 的 $p=2,\ G(x)=x^a$，该积分至多 $A^a$。因为 $f^a$ 对应一个允许的插值函数，(E4) 成立。(E1)–(E2) 及 $w_a(b)\le b^a/\Gamma(a+1)$ 即给 (E3)。如果不用上述外部定理，(E1)–(E2) 的已知节点版和全部整数指数仍成立。

## 3　同源允许的指数

按 [READER §2](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/READER.md) 的单自旋二质量壳，$\lambda>0,\ x=E^2/\lambda-1$。方向积分后的对数斜率为
$$
             \frac{(1+x)(45+90x+20x^2)}{x(45+30x+4x^2)} .
$$
导数的符号是 $32x^4+144x^3+72x^2-540x-405$ 的符号，恰有一个正根，在它前后依次为负、正。以有理二分及正多项式端点代入，最小斜率在 $(3.77631419082088347,3.77631419082088349)$。只用正壳时不能再提高这个斜率。脚本保留方便作四次根运算的 $a=19/4$。只给密度非降的曲线用 $a=1$。上端在实测很接近零的谱区也要求真实角平均和原反射归一。

## 4　实际有限行

运行 **python3 -B edge.py --layer layer-example.json**，用 $l=1,\ t=(1,3/2,2),\ b=1/12$，参考读数假定 $d(c)\le1/200$。本例 $Ab=3/4$。按 (E1) 支付的值小于 $0.000370$，(E2) 的系数小于 $0.000322440$，故同一窗
$$
                    \Omega_b<1.612198\cdot10^{-6}.
$$
同一组输入用 [MOMENT](MOMENT.md) 的整次层给 $1.130970\cdot10^{-5}$，不用逆的 (E3) 给 $1.618343\cdot10^{-5}$。三者只说明给定节点及同一假设上端时的算术能力。本例前提可以对任一和为一的冻结向量核验。**--emit** 另给一把针对参考幂律的有理方向。验它自己的 $d(c)$ 时要重用同一真空、相与误差。不会自动把示例假设赋给它。

[edge.py](edge.py) 用有理数的四次根定向取整。精确求逆的是已取整的参考矩阵 $M$，误差 $\|G_a-M\|_2\le n2^{-p}$。若 $\delta=n2^{-p}\|M^{-1}\|_\infty<1$，则 $(1-\delta)M\preceq G_a\preceq (1+\delta)M$。以此包围 $k_a$。对 $\Gamma(3/4)$，积分到 $81$，余项至多 $e^{-81}/3$。有限段用交错奇偶 Taylor 多项式定向积分。拒绝重复节点、负窗、精度不足及未证 (E1) 的输入。**--layer** 只读同一示例的时间、窗口、归一、精度和可选上端，忽略用于另一个程序的 power 与 steps。完整输出见 [edge-table.json](edge-table.json)。

[HANKEL](HANKEL.md) 给出 $n$ 大、$Ab$ 固定时 (E2) 的常数。依然须在真实物理格上估计 $d(c)$。仅凭 $b$ 随阶变小，窗中权重趋零与无隙完全相容。
