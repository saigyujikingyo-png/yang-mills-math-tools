# 相位插入的全部低能和与谱尾

本页把 [中性谱的有限秩比较](../../../../scalar/local_flux_purity.md) 推到全部有序能级、非均匀权和矩阵相位。适用于 [CUT](CUT.md) 的电角色、[COMBINED](COMBINED.md) 的标架及 [COMPONENTS](COMPONENTS.md) 的有限分支表示。仍以同一真实裸作用为共同核。热迹逐点支配本身一般不能直接控制删除若干首项后的谱尾。

## 1　核的比较

在一份有限测度空间上，\(T\) 为非负核的半正定紧算子，\(K\) 为作用于 \(\mathbb C^d\) 值函数的半正定紧算子。假定
\[
                         \|K(x,y)\|_{\rm op}\le T(x,y)
\]
几乎处处，以下可先假定两核平方可积。记各自递减本征值为 \(\mu_i\) 和 \(\lambda_i\)，\(\mu_1>0\)。对任意有限非增非负权 \(w_1,\ldots,w_r\)，
\[
 \boxed{\quad
    \left(\sum_{i\le r} w_i\lambda_i\right)^2
       \le \mu_1\left(\sum_{i\le r}w_i\right)
                       \left(\sum_{i\le r}w_i\mu_{\lceil i/d\rceil}\right).
       \quad}                                                      \tag{51}
\]
若原有的是两个自伴核的逐点支配，标量核逐点非负，先同时取平方，不要求原核半正定。

**证明。** 取 \(K\) 的前 \(r\) 个正交归一本征函数 \(f_i\)，不足可只取正项。令 \(F(x)\) 为列向量 \(\sqrt{w_i}f_i(x)\) 排成的 \(d\times r\) 矩阵，
\(P(x)=(F(x)^*F(x))^{1/2}\)，\(h(x)=\|P(x)\|_{\rm HS}\)。把核展开取迹，用 Schatten Hölder，
\[
 \begin{split}
 \|F(y)F(x)^*\|_1
 &\le\|P(y)P(x)\|_1\\
 &\le \|P(y)^{1/2}\|_4\,
      \|P(y)^{1/2}P(x)^{1/2}\|_2\,\|P(x)^{1/2}\|_4\\
 &=\sqrt{h(x)h(y)\operatorname{Tr}(P(x)P(y))}.
 \end{split}
\]
取加权核 \(T(x,y)\) 下的 Cauchy 不等式，令 \(R\) 为标量正算子，其核是 \(\operatorname{Tr}(P(x)P(y))\)。得到
\[
   \left(\sum w_i\lambda_i\right)^2
         \le\langle h,Th\rangle\operatorname{Tr}(TR)
         \le\mu_1(\sum w_i)\operatorname{Tr}(TR).
\]

还需控制 \(R\) 的有序谱。取极分解 \(F=VP\)，\(V\) 为点态部分等距，\(P=V^*F\)。对任意 \(l\) 个标量正交归一函数 \(g_a\)，
\[
 \sum_{a=1}^l\langle g_a,Rg_a\rangle
     =\sum_{i=1}^r w_i\sum_{a=1}^l\sum_{j=1}^r
                    |\langle g_a V e_j,f_i\rangle|^2 .
\]
右边每个 \(i\) 的内和至多 1，由对 \(V^*f_i\) 各坐标作 Bessel。把内和再对 \(i\) 求和，由对 \(g_a V e_j\) 作 Bessel，至多 \(\sum_a\int |g_a|^2\operatorname{Tr}(V^*V)\le ld\)。故原加权和至多 \(\sum_{i\le ld}w_i\)，权列补零。取 \(g_a\) 为 \(T\) 的前 \(l\) 个正交本征函数，对 \(\mu_l\) 分部求和，即
\(\operatorname{Tr}(TR)\le\sum_i w_i\mu_{\lceil i/d\rceil}\)。得证。该证明保留矩阵相位，未在连续极限把每一个格步误付一个 \(d\) 的乘因子。

## 2　物理低能和

在 [CUT](CUT.md) 上取固定 \(m\)，带 \(\chi\) 的核由同一 \(m\)、\(\chi=1\) 的非负核逐点支配。规定失败时两者一起取零，故可直接同时平方。标架情形把标架也算在标量基础空间，仍取 \(d=1\)。在 [COMPONENTS (39)](COMPONENTS.md) 的同一 \(\alpha\) 上，取 \(\rho\) 与平凡表示比较，\(d=\dim\rho\)。核平方都在步骤 \(2a\)。在共同实谱表上记有相位和无相位的有序绝对能量为 \(E_i\) 和 \(B_i\)，使用同一体积减法。只讨论无相位首项有限的情形。则
\[
 \boxed{\quad
    2\sum_{i=1}^r (E_i-B_1)
          \ge\sum_{i=1}^r (B_{\lceil i/d\rceil}-B_1)
                     \qquad(r\ge1) .
       \quad}                                                      \tag{52}
\]
若 \(E_r\) 有限，在 (51) 取前 \(r\) 项等权，除 \(\mu_1^2\) 并按格距 \(2a\) 作一阶比较。每一项
\((1-e^{-2a x_a})/(2a)\) 在 \(x_a\to x\in[0,\infty]\) 时趋 \(x\)，无相位前 \(r\) 个所需能量也必有限。若 \(E_r\) 已无穷，按扩充实数的和解释。一次物理聚点后 (52) 在第二次提取仍闭。所有相对能量非负，由核支配和首值范数得到。

对 \(j\ge1\)，令 \(l=(j-1)d\)，对每个 \(t>0\) 有删头谱尾比较
\[
 \boxed{\quad
   \sum_{i>l}e^{-2(l+1)t(E_i-B_1)}
          \ \le\ d\sum_{i\ge j}e^{-t(B_i-B_1)} .
       \quad}                                                      \tag{53}
\]
事实上对 \(r>l\)，非减非负列 \(x_i=E_i-B_1\) 满足
\((l+1)\sum_{i=l+1}^r x_i\ge\sum_{i=1}^r x_i\)。用 (52)，丢掉右边头 \(l\) 项，得剩余两列从起点到每个 \(r\) 的初段和比较。对任意 \(s>0\)，\(\sum_i(s-x_i)_+\) 等于所有前缀的长度乘 \(s\) 减前缀和的最大值。故相同方向的指数和比较由
\(e^{-tx}=\int_0^\infty t^2 e^{-ts}(s-x)_+ds\)
得到，取极限即 (53)。

例如同磁值的每个电角色，在删除一个首态、时间取 \(4t\) 后，余下的真空归一热量至多平凡角色在 \(t\) 删一个首态的尾。把磁值固定为零的 \(c^3\) 个角色合并成 \(\mathcal Z(0,0)\)，可得
\[
 \sum_{i>c^3} e^{-4t(E^{\rm all}_i-B_1)}
            \le c^3\bigl(e^{-t\log\lambda_*}Q_*(t)-1\bigr),
 \qquad \log\lambda_*=-B_1 .                                      \tag{54}
\]
全谱最重的 \(c^3\) 项至少和每个扇区各取一项一样重。这一式只比较同一空间截面。它没有宣称非零磁面背景与零磁面背景的核存在点态支配，也没有从 (52) 单独推出中性真空已隔离。
