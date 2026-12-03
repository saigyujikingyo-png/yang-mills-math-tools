# 原 Wilson 有限圆上把远端词移进负臂

**结论。** 沿用[上游裸面估计的假设](../angular-pairs/BARE.md)，普通各向同性 SU(2)，\(\beta\ge2\)，空间各偶周期至少四，时间周期 \(8n\)。原 F 和任意非恒等法向差 f 不变。正臂仍取 n、2n 两列。两片为 \(0,4n\)，第一试词是 \(f(0)\)，第二试词取 \(f(-4n+s)\)，其中 \(s=0,\ldots,n\)。给定原两片后，将第二词在 k 条条件独立负臂上平均。\(k=\infty\) 表示完整条件投影。记最优二次响应为 \(M_k=L^*K_k^{-1}L\)。令
\[
 \alpha_s=v_{2n+s}/v_{2n},\qquad r=2870^{-n},\qquad
 \rho_k=1+(\alpha_s^{-2}-1)/k.
\]
则原同一未横差分母 D 上有
\[
 \boxed{\quad M_k\succeq\frac{r^4}{1260^2\,\rho_k}\,D,\qquad
   1\le\rho_k\le 1+(2870^{2s}-1)/k .\quad}                         \tag{11}
\]
因而 \(s=n\) 时用一次真正的条件投影仍保留 \(r^4\) 的幂次。若使用未投影的单份负臂，保证退到 \(r^6/1260^2\)。在 \(s=0\) 原稿的 451 常数更好。这里全是有限热圆结果，\(n\to\infty\) 的统一正比例未得到。

## 1　保住归一化后的响应

采用 \(v_j=E[f(0)f(j)]\) 的单格下标。原正反谱给
\(v_j=\int (x^j+x^{8n-j})d\nu,\ 0<x\le1\)，故 \(v_j\) 在半圆内非增，整个序列对数凸。令
\[
 \gamma=1/(72\beta^2),\quad B=25/(8\beta^2),\quad
 d\mu=(1-x)(1-x^{8n-1})d\nu .
\]
[两片私有边和修正逆矩](../angular-pairs/BARE.md)给 \(v_0\le B,\ D\preceq2BI,\ \mu(1)\ge\gamma\) 以及
\(\int(1+x^{-1})d\mu\le2871\gamma\)，其中 \(\mu(1)\) 表示总质量。故归一 \(\mu\) 下 \(E_\mu x\ge1/2870\)。权 \(1+x^{8n}\) 非减而 \((1-x)(1-x^{8n-1})\) 非增，按两个自变量交换配对，
\[
 \frac{v_1}{v_0}\ge\frac{\int x(1+x^{8n})d\nu}{\int (1+x^{8n})d\nu}
      \ge E_\mu x\ge1/2870 .
\]
因此所有相邻比值不低于 \(1/2870\)。特别地 \(\alpha_s\ge2870^{-s}\)。另有
\[
 \begin{split}
 v_n-v_{2n}
 &=\int x^n(1-x^n)(1-x^{5n})d\nu\\
 &\ge (5/7)\int x^n d\mu\ge (5/7)\gamma r.
 \end{split}                                                       \tag{12}
\]
\(n=1\) 时用前五项几何和的平均不低于前七项平均。\(n\ge2\) 时 \(1-x^n\ge(1+x)(1-x)\)，且 \((1+x)(1-x^{5n})\ge 1-x^{8n-1}\)。

## 2　条件积分与普通读法的差别

第二试词和两正臂的距离折返成 \(3n+s,2n+s\)。它的反射成本是 \(v_{2s}\)，普通成本为 \(v_0\)。两个试词的交叉成本是 \(v_{4n-s}\)，不会因增加独立臂数而消失。于是
\[
 L=\begin{pmatrix}v_n&v_{2n}\\v_{3n+s}&v_{2n+s}\end{pmatrix},
 \quad
 K_k=\begin{pmatrix}v_0&v_{4n-s}\\v_{4n-s}&v_{2s}+(v_0-v_{2s})/k\end{pmatrix}.
\]
将第二试词除以 \(\alpha_s\)。因 \(s\le n\)，对数凸性给
\(v_{2s}/v_0\le(v_{2n+s}/v_{2n})^2\)，逐项比较前 \(2s\) 个相邻比与从 \(2n\) 起的 s 个比各用两次即可。由此重标后的成本 \(K'_k\preceq2B\rho_k I\)，这里使用正性和迹，交叉仍在原矩阵中。重标后的响应
\[
 L'=\begin{pmatrix}v_n&v_{2n}\\\eta v_{2n}&v_{2n}\end{pmatrix},
       \quad \eta=v_{3n+s}/v_{2n+s}\le1
\]
有 \(\det L'\ge v_{2n}(v_n-v_{2n})\)，且 \(\|L'\|_F\le2v_n\)。由 (12) 和 \(v_{2n}/v_n\ge r\)，
\[
          \sigma_{\min}(L')\ge (5/14)\gamma r^2 .
\]
响应可逆也排除零成本方向。取理论总体系数 \(X=L'/(2B\rho_k)\) 即得 \(M_k\succeq L'^*L'/(2B\rho_k)\)。最后用 \(D\preceq2BI\) 和 \(2B/\gamma=450\)，给出 (11)。[实算](WILSON.md)只用固定的回溯有理矩阵，未在同一数据内以总体逆矩阵作证。

### 只用同圆原矩的替换

在使用 \(\gamma,B\) 之前停下，用实际 \(\operatorname{tr}D=c_{2n}+c_{4n}\) 和重标后迹 \(\le 2v_0\rho_k\)。同一证明给
\[
 M_k\succeq
 \frac{v_{2n}^2(1-v_{2n}/v_n)^2}
 {8v_0\rho_k(c_{2n}+c_{4n})}\,D .                                  \tag{13}
\]
若能够独立证明同源 \(v_{2n+s}/v_{2n}\ge c>0\)，固定 k 的这一项代价就至多为 \(1+(c^{-2}-1)/k\)。其余空间响应和长时衰失仍需另行解决。改变时间周长后折返下标要重新计算。
