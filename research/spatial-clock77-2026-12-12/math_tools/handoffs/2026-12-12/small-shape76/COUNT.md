# 一井一支的计数与全谱隙

用 [RELATIVE (1229)–(1237)](RELATIVE.md) 及 [CAPS (1243)–(1245)](CAPS.md)。以下在真实物理 Hilbert 空间上，不用慢簇的渐近系数。令 \(\lambda_{\chi,2}\) 为同一角色中的第二个谱值，按重数计，必要时按零补足。平凡角色首值为 \(\lambda_0\)。

## 1　对整个高谱子空间的质量估计

取转移全部谱值至少为 \(\lambda_0(1-L^3 h^{2/3})\) 的谱子空间 \(\mathcal H_*\)。对任一归一向量 \(f\in\mathcal H_*\)，有
\[
      \int D_1|f|^2\le C L^4 h^{2/3},\qquad
       \int_{\{S_{\rm mag}>C_1 V h^2\}}|f|^2
                             \le4 e^{(C-C_1)V}.
                                                                    \tag{1246}
\]
第一式用 (1232) 和
\((1-L^3h^{2/3})e^{-C L^3 h^{2/3}}\ge1-C' L^3 h^{2/3}\)。
第二式取 \(g\) 为该子空间上转移逆作用于 \(f\)，则 \(f=B_hg\) 且
\(\|g\|\le2/\lambda_0\)。左端磁半权在所删区至多 \(e^{-C_1 V/2}\)，其余电卷积和右磁半权均为收缩。取范数平方并用 \(\lambda_0\ge e^{-C V}\) 即证。这里对线性组合也成立，避免了只控制单个本征函数的不足。

选 (1243) 的 \(C_0,C_1\) 足够大，由 (1246) 在 \(\bigcup_\eta\mathcal G_\eta\) 上至少保留 \(7/8\) 质量。若 \(f\) 在单一角色内，绝对值对 \(\mathcal Z\) 不变，故每井质量至少 \(7/(8|\mathcal Z|)\)。真空同样成立。

## 2　非平凡中心角色的首支

令 \(\mu(dX)=\psi(X)^2 dX,\ u=f/\psi\)。任意物理归一向量和整数 \(m\ge1\) 都满足
\[
 1-\langle f,(B_h/\lambda_0)^m f\rangle
   =\frac1{2\lambda_0^m}
     \iint\psi(X)(\Pi B_h^m\Pi)(X,Y)\psi(Y)
                         |u(X)-u(Y)|^2\,dX\,dY .
                                                                    \tag{1247}
\]
由对称性、\(\Pi\psi=\psi\) 和首态方程直接展开。因转移为正半定收缩，左端不超过
\(m(1-\langle f,B_h f\rangle/\lambda_0)\)。

对非平凡 \(\chi\) 取角色首态 \(f\)。由 (1237)，对充分小 \(h\) 此向量在 \(\mathcal H_*\)。取达到 \(S_{\chi,L}\) 的轴和 \(z\)，使用 (1245) 第一行，以 \(m=N+2k\) 在 (1247) 只留一对 \(\mathcal G_1,\mathcal G_\xi\)。则
\[
 m(1-\lambda_{\chi,1}/\lambda_0)\ \ge\
  \frac12 e^{-(1+C\sqrt{\epsilon}+o_\epsilon(1))S_{\chi,L}/h}
    \int_{\mathcal G_1^2}|u(X)-\overline{\chi(\xi)}u(Y)|^2
                                                 \,d\mu(X)d\mu(Y).
\]
最后一项展开后至少为
\(2(1-\max(0,\operatorname{Re}\chi(\xi)))\mu(\mathcal G_1)
                                      \int_{\mathcal G_1}|f|^2dX\)，
这是固定正数的下端，因为实际角色表有限且 \(\chi(\xi)\ne1\)。取负对数，\(h\log m/S_{\chi,L}\le C_\epsilon h L|\log h|\to0\)，再令 \(\epsilon\downarrow0\)，与 (1237) 合并得到 [RELATIVE (1231)](RELATIVE.md)。

## 3　任意角色中的第二支

即使中心平凡，仍有
\[
        \boxed{\qquad
           \frac{-h\log(1-\lambda_{\chi,2}/\lambda_0)}
                            {A_{\min}}\longrightarrow 0 .
           \qquad}                                                  \tag{1248}
\]
若 \(\lambda_{\chi,2}\) 低于 \(\mathcal H_*\) 的界，分子除以 \(A_{\min}\) 至多 \(C h L|\log h|\to0\)。否则在该角色最上两条正交本征向量的复线性张成中，取归一 \(f\) 使
\(\int_{\mathcal G_1}u\,d\mu=0\)。这是一个线性约束，允许两条谱值相同。它仍满足 (1246) 且按中心等分质量。

在 (1247) 取 \(m=2k\)，用 (1245) 第二行只留 \(\mathcal G_1^2\)。于是
\[
 2k(1-\lambda_{\chi,2}/\lambda_0)
 \ \ge\ e^{-o(1) A_{\min}/h}\,
              \mu(\mathcal G_1)\int_{\mathcal G_1}|f|^2\,dX .
\]
这里左端因所取向量在最上两条中而放大，右端因选定的单井零均值恰好消去了交叉项。由 \(h\log(2k)/A_{\min}\to0\) 即得 (1248)。

因此若中心非平凡，对小 \(h\) 全部物理谱中最上面的 \(|Z|^3\) 条正谱值恰好每个角色一条，每条在自身角色内简单，相异角色之间允许相等。因为每个 \(S_{\chi,L}\ge c A_{\min}\) 而 \(A_{\min}/h\to\infty\)，这些首支与任何角色的其余谱值严格分开。若记 \(\lambda_{\rm next}\) 为全球真空之后的物理谱值，则
\[
       \boxed{\qquad
       \frac{-h\log(1-\lambda_{\rm next}/\lambda_0)}
                  {\max_{\chi\ne1} S_{\chi,L}}\longrightarrow1 .
       \qquad}                                                     \tag{1249}
\]
也可把 \(1-\lambda_{\rm next}/\lambda_0\) 换为
\(-\log(\lambda_{\rm next}/\lambda_0)\)，相对误差趋零。各角色首支的相对式对有限表一致，故在形状随 \(h\) 变化时直接取最大仍成立。若中心平凡，(1248) 只把指数尺度上的非零分裂排除，没有指定实际的多项式幂次。
