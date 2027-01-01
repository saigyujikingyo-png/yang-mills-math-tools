# DC · 非完全热化时，用有限个方向相关量付路径误差

**PROVED-DRAFT。** [PA2](PATH.md) 的独立重抽在大盒很贵。这里保留实际中间转移，不要求存在一致的 Markov 链谱隙。结论控制的是估计器相对边缘亲和的损失，不能用作物理谱隙。

## DC1 · 有限有序乘积

固定外记录 r。用 $u_j=\sqrt{\pi_j}$ 表示第 j 个隐藏 Gibbs 律相对公共底测度的单位平方根。$P_j$ 为该律的可逆 Markov 算子，$K_j=u_jP_ju_j^{-1}$ 是公共二范数空间上的自伴压缩。假设反向日程满足 PA1。记 $v_0=u_0,\ v_j=K_jv_{j-1}$，$1\le j<N$。则路径亲和相对外层亲和的逐记录因子是

$$
 F_r=\langle u_N,v_{N-1}\rangle\in[0,1].
$$

确切地，给定 r 后正反路径有端点密度 $\pi_0,\pi_N$，各中间转移的正反几何均值是 $u_j(x)P_j(x,dy)/u_j(y)$，由详细平衡成立，依次相乘即得。含拒绝原子的核也按同一测度关系。故 $A_{\rm path}=\int\sqrt{p(r)p(Jr)}F_r\,dr$。实际每层可为任意可逆整次更新，无须是单键。此处用双向对称方案，非可逆扫描须另推。

记 $c_j=\langle u_j,u_{j+1}\rangle$，$d_j=u_{j+1}-c_j u_j$，$0\le j<N$，$D=\sum_j(1-c_j)$。对 $1\le j<N$ 任取向量 $\phi_j$，置
$$
 L_j=I-K_j^2,\quad
 E=\sum_{j=1}^{N-1}\langle\phi_j,L_j\phi_j\rangle,\qquad
 R=\sum_{j=1}^{N-1}\|K_j d_j-L_j\phi_j\|.
$$
有
$$
 \boxed{1-F_r\le D+R+\sqrt{E(1-F_r^2)}.}\tag{DC1}
$$

证明。$\langle u_{j+1},v_j\rangle=c_j\langle u_j,v_{j-1}\rangle+\langle K_j d_j,v_{j-1}\rangle$。第一步从 $c_0$ 开始。逐步取差，因振幅不超过 1，标量部分至多损失 D。将第二项分为残差和 $L_j\phi_j$，后者总价至多
$$
 \sqrt{E\sum_j\langle v_{j-1},L_j v_{j-1}\rangle}
 =\sqrt{E(1-\|v_{N-1}\|^2)}\le\sqrt{E(1-F_r^2)} .
$$
这也解释为何要在全部方向保留残差。没有假定不同温度的转移彼此可交换。若 $b=1-D-R>\sqrt E$，直接解二次式得
$$
 F_r\ge\frac{b-\sqrt{E(1+E-b^2)}}{1+E}>0.
$$
不解二次式用 $b-\sqrt E$ 亦可。若在外层亲和加权律下只对某些 r 通过，须保留那些记录的实际权重。加权坏集质量可由两个外层记录坏集概率的几何平均上界。

## DC2 · 不求逆，不制备平方根向量

回到第 j 个 Gibbs 空间。线性插值的等步长日程给
$$
 f_j=\frac{e^{\ell_r/(2N)}}{\sqrt{\mathbb E_j e^{\ell_r/N}}}-c_j,\qquad
 c_j=\frac{\mathbb E_j e^{\ell_r/(2N)}}{\sqrt{\mathbb E_j e^{\ell_r/N}}},\qquad d_j=u_j f_j .
$$
常量偏移可在指数内消掉。$C_j(k)=\langle f_j,P_j^k f_j\rangle_{\pi_j}$ 是同温度的平稳相关。对任意整数 $m\ge0$ 取
$\phi_j=\sum_{a=0}^{m-1} K_j^{2a+1}d_j$，空和为零。直接消项给
$$
 E_j=\sum_{a=1}^m[C_j(2a)-C_j(2m+2a)],\qquad
 R_j=\sqrt{C_j(4m+2)}.
$$
可按温度选不同 m。$\sum E_j=E$、$\sum R_j=R$。所需最长相关只有 $4m+2$ 步，无全谱逆。正项取上界，负项取下界。若出现接近零的平方读数，需要独立核查置信区间。也可用更小残差的其他完整试探。**付出的新输入是若干中间平衡律上的真实相关和归一比**，不应拿 PA1 的非平衡路径直接当这些律。若不能提供，PA1 的单向性仍成立。

若添加任意独立、各温度不变的旁观变量，令更新为两核直积，旁观更新甚至可以是恒等，所有 $c_j,C_j$ 不变。于是全局没有遍历性也可能验证路径读数。这不涉及对物理哈密顿量添加旁观扇区。

[direction.py](direction.py) 精确核验不对易的二态有序乘积、有限 Poisson 残差及恒等旁观变量。借入 [Sherlock 的可逆转移谱表示](https://chrisgsherlock.github.io/ResearchTutorials/L2var.pdf#page=3)、[Aldous–Fill 的 Dirichlet 型](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S6.html) 和 [Green–Kubo 与 Poisson 方程](https://www.ma.imperial.ac.uk/~pavl/gk.pdf#page=7)。这里按短路径的变温次序直接推导，未使用无穷和的可逆性。
