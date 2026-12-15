# 变分率两端的首常数

接 [RATE (V1)–(V3)](RATE.md)。这里先在每个固定 \(a\in(0,m)\)
取弱耦合体积率，再使 \(a\) 靠近端点。记
\[
   S_*=\sup_{0\ne u\in C_c^\infty(\mathbb R^4)}
                 \frac{\int |u|^4}{(\int|\nabla u|^2)^2},\qquad
   T_*=\max_{|v|=1}\operatorname{tr}S_v^2,\qquad
   J=\frac{4\pi^2}{3 S_* T_*}.
\]
\(S_*\) 有限见 (V6)。可取非负测试，因为取绝对值再作非负核逼近不增梯度上端。
伴随共轭不改变 \(T_*\)，最大点可取在闭室。基本 \(SU(2)\) 有 \(T_*=32\)。

**结论六。**
\[
 \boxed{\qquad
       I(a)\sim K a^{-2}\log(1/a)\quad (a\downarrow0),\qquad
       I(m-\delta)\sim \frac{J}{\log(1/\delta)}
                              \quad(\delta\downarrow0). \qquad}       \tag{W1}
\]
因此 \(I^{-1}(w)\sim\sqrt{K\log w/(2w)}\) 当 \(w\to\infty\)，
而 \(\log[1/(m-I^{-1}(w))]\sim J/w\) 当 \(w\downarrow0\)。
后一式属于极限曲线，不宣称可直接用于任意随 \(\beta\) 趋零的 \(w_\beta\)。

第一式由 [RARE (R1)](RARE.md) 及 (V2) 的量词直接核对。
对任意 \(a_j\downarrow0\)，取 \(\beta_j\to\infty\) 充分大，
使 \(-\beta_j^{-2}\log N_{\beta_j}(a_j/\beta_j)\) 与 \(I(a_j)\)
相差至多 \(1/j\)。代入 (R1) 得第一式。
这条对角法使用了 (R1) 允许 \(\beta E\) 任意缓慢趋零。

## 1　四维对数损失

记 \(D_v(t)=m t |v|^2-B_v(t)\)，
\(A_v=3\operatorname{tr}S_v^2/(16\pi^2)\)，\(A_*=\max_{|v|=1}A_v\)。
对单位 \(v\)，一致有
\[
             D_v(t)=A_v t^2\log(1/t)+O(t^2)
                                    \quad(t\downarrow0).            \tag{W2}
\]
在 \(\lambda(p)<C t\) 处用 \(y-\log(1+y)\le y\)，贡献 \(O(t^2)\)。
外部取 \(C\) 够大，逐根 \(y=2t s/\lambda\) 用
\(y-\log(1+y)=y^2/2+O(y^3)\)，
余项由 \(Ct^3\int_{\lambda\ge Ct}\lambda^{-3}=O(t^2)\)。
因 \(\lambda=|p|^2+O(|p|^4)\)，
\[
     \int_{\lambda\ge Ct}\lambda^{-2}\frac{dp}{(2\pi)^4}
                =\frac1{16\pi^2}\log(1/t)+O(1).
\]
乘以 \(3/2\) 及平方项的 \(2\) 得 (W2)，不需要非零特征值离零有统一下端。
由齐次缩放及 \(D_v(t)\le m t|v|^2\)，全域上有
\[
   D_v(t)\le A_*t^2 |v|^4
         \left[\log(1+1/(t|v|^2))+C\right] .
\]
零向量按连续延拓取零。

## 2　不依赖试函数形状的下端

令 \(Q=\int |f|^4,\ G=G(f)\)。对归一的室值测试有
\(Q\le S_* G^2\)，由模长梯度不增。
以 \(|f|^4/Q\) 作概率，用对数凹性及
\(\int_{\{f\ne0\}} |f|^4/|f|^2=1\)，得
\[
 \int D_f(t)\le A_*t^2 Q[\log(1+1/(tQ))+C]
       \le A_* S_* t^2 G^2[\log(1+1/(tS_*G^2))+C].
\]
第二步用 \(x\log(1+c/x)\) 递增。
写 \(L=\log(1/\delta)\)，在
\(I_f(m-\delta)=\sup_t\{(G+\delta)t-\int D_f(t)\}\)
中取 \(t=(G+\delta)/(2 A_* S_* G^2 L)\)。
对数至多 \(L+\log L+O(1)\)，对全部 \(G>0\) 一致。故
\[
       I_f(m-\delta)\ge
         \frac{(G+\delta)^2}{4 A_*S_* G^2 L}
            [1-O((1+\log L)/L)]\ge\frac{1-o(1)}{4 A_* S_* L}.
\]

## 3　匹配上端

取固定非负光滑归一测试 \(u\) 和达到 \(A_*\) 的室内或室壁单位向量 \(v\)，
\(f=uv\)，\(Q=\int u^4\)，\(G=\int|\nabla u|^2\)。
由 (W2) 和固定支撑上 \(u^4|\log u|\) 可积，
\(\int D_f(s)=A_* Q s^2\log(1/s)+O_f(s^2)\)。
对 \(d\downarrow0\)，
\[
    \sup_{s\ge0}\{d s-\textstyle\int D_f(s)\}
               \sim\frac{d^2}{4 A_*Q\log(1/d)} .
\]
下端代入 \(s=d/(2A_*Q\log(1/d))\)。上端只需 \(s<d\)，
因为 \(\int D_f(s)/s\) 递增，在 \(s=d\) 已大于 \(d\)。
此区间用 \(\log(1/s)\ge\log(1/d)\) 后作二次优化。
令 \(b^2=G/(\delta L)\)，\(f_b(x)=b^{-2}f(x/b)\)，
则 \(I_{f_b}(m-\delta)\) 是上式在 \(d=\delta+\delta L\) 的值乘 \(b^4\)。
得到上极限 \(L I(m-\delta)\le G^2/(4 A_* Q)+o(1)\)。
最后令 \(Q/G^2\to S_*\)，与下端一致，常数 \(1/(4A_*S_*)=J\)。
