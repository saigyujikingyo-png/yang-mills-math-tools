# 只用 64 个胞的两位检验

2026-12-17，EC66–70。若要看能否多一幂 \(\log X\) 或一幂 \(X\)，不必采用 [EC16](PROPAGATION.md) 的大带数。这里给出 [EC50](BITS.md) 在 \(D=1\) 的较小几何，沿 [EC1–4](SETUP.md) 的原限序。代价是允许预先删去任意小的固定比例。最后的两位互信息仍按全部原号统计。

## 1　几何和主方向

取
\[
 m=14,\quad t_h=\lfloor hL/14\rfloor,\quad
 b=\lfloor L/256\rfloor,\quad \sigma=b/L,\quad d=4\sigma,\quad
 N=2,\quad s=4d,\qquad
 i=\lceil L/31\rceil,\quad o=\lfloor L/29\rfloor .
 \tag{EC66}
\]
短胞、切口和外权定义不改。每组中心两边各两个胞。半宽至多 \(1/32<1/31\)，而 \(2/29<1/14\)，所以所有外壁带互不相交。每一侧三个近邻组连外壁都在四分之一周内，因 \(3/14+1/29<1/4\)。固定正余量吸收取整。对面的第七个中心恰在半周处。读 EC43 时将每侧延至 32 个胞，保留整数余弧 \(L/2-128b\)，故共读 64 个胞。14 组只用于构造试函数，最终的频率表只读以零为中心的这一圈。

固定任意小的 \(\omega>0\)。在 EC8 用 \(R_j\le C_\omega/X\) 代替 \(X^{-\eta}\)，在 EC17 后用 \(|\alpha_j-1|\le C_\omega/\sqrt X\) 筛号。由总和界，两次合计只删至多 \(\omega X\) 个号。EC7–9 的证明仍成立。在余下各号上，
\[
 \|H_j(I-P_j)\|_{\mathrm{HS}}^2\le4\|H_j^2-H_j\|_{\mathrm{HS}}^2
   \le C_\omega/X,\qquad
 \|H_j^2(I-P_j)\|_{\mathrm{HS}}^2\le C_\omega/X^2 .
 \tag{EC67}
\]
第一式对每个非主根用 \(|1-x|\ge1/2\)，第二式用平方和的平方。由 \(X_c T_j\asymp1\) 和 EC44，主根必存在。

## 2　一次不同号就可压低一条臂的传递

仍取 \(D_j=W_s-H_j^4,\ g_*=1/2-s\)。因 \(X_cd_j\le C_\omega/X\)，
\[
 0\le\operatorname{Tr}(H_j^4 W_{g_*}D_j W_{g_*})
      =X_c\Pr\{B_0=j,\ B_7\ne j\}\le C_\omega/X .
\]
按 EC67 将 \(H_j^4\) 换成 \(\nu_j^4P_j\)，迹误差至多 \(C_\omega/X^2\)。EC18 把 \(W_{g_*} f_j\) 换成 \(\alpha_j^{2g_*} f_j\)，两次替换合计误差至多 \(C_\omega\sqrt{v_j}\)。标量 \(\nu_j^4\alpha_j^{4g_*}\) 有固定正下端，所以
\[
 |\langle f_j,D_j f_j\rangle|
             \le C_\omega(X^{-1}+\sqrt{v_j}),\qquad
 \|D_j f_j\|\le C_\omega(X^{-1}+\sqrt{v_j}).
 \tag{EC68}
\]
第二式的正交分量是 \((I-P_j)W_s f_j\)，直接用 EC18。第一式借的是原圆的错号频率。只知道 \(\nu_j,\alpha_j\) 各距一 \(O(X^{-1/2})\) 时尚不能推出这个上端。这里没有假定 \(D_j\) 为半正定。

## 3　每侧各看三个邻居

在 [EC12–15](BRIDGE.md) 取 \(\gamma=1/3\)。给定 \(j\) 时 \(d_j\le C_\omega/X^2\)。EC3、EC14 给每个
\(Y_{lj}=J_{lj}(1-w_{lj})^2\)
的外壁插入核平方范数 \(\le C_\omega X^{-2/3}\)。这次不用 EC15 的大 \(r\) 要求，直接处理该式第二行的外权。

固定源组 \(h\)，只保留左右各三个近邻的六项因子。每侧分开处理。若有不报 \(j\) 的近邻，就选一处，保留该处的 \(D_j\) 并舍去这一侧其他因子，按三处取并。若三处都报 \(j\)，则保留这三个 \(Y_{lj}\)。两种选择的四分之一周传递均记 \(R\)，首变量在源边界。第一种 \(R^*f_j\) 先经一段空弧，再经 \(D_j\)，最后经其余空弧，因而可依次用 EC18、EC68。第二种直接用三个插入核的范数相乘。结果是
\[
 \|R\|_{\rm op}\le C,\qquad
 \|R^*f_j\|\le C_\omega(X^{-1}+\sqrt{v_j}),\qquad
 \|R^*H_j^2\|_{\mathrm{HS}}^2\le C_\omega(X^{-2}+v_j).
 \tag{EC69}
\]
末式用 EC67。左右任意两种选择都可代入 EC21 的迹配对。对于标量误差，所有组都报 \(j\) 时取任意三个 \(Y_{lj}\)，有 \(E\prod Y_{lj}\le C_\omega/X^2\)，其他情形用 \(d_j\) 和 EC14。故
\[
 XL^2\ell\,\|{\cal D}F_j\|^2\le C_\omega(v_j+X^{-2}),\qquad
              \|F_j-I_j\|^2\le C_\omega/X^2 .
\]

EC44–46 的证明照用 \(K=64\) 和 EC67，其误差改为 \(C_\omega(X^{-2}+L^{-2})\)，在原限序取 \(L\ge X\)。EC48–50 的筛选再去任意小比例，取总删号质量低于 \(1/8\)。令 \({\cal I}_{64}\) 为此次 EC47 的全体原号平均，得到
\[
 \boxed{\qquad
 m_A\ge {c XL^2\ell\over
       \sqrt{{\cal I}_{64}}+
         X{\cal I}_{64}/\log(2+X^2{\cal I}_{64})+X^{-1}} .
 \qquad}
 \tag{EC70}
\]
使用 [EC52–56](APPLICATION.md) 时可取同一分母。较小几何没有主张 [EC27](ECHO.md) 任意忽略对手数的删号估计，后者仍按其自身几何。
