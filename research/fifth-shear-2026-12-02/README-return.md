# 单副本首返与两个不交谱段

此补充适用于同一 GitHub 发行版的 wilson-two-ends.zip。先解压主包，再将 wilson-two-ends-return.zip 解压到同一位置，然后进入 wilson-two-ends 目录。两个包没有同名文件。

[证明、运行命令与适用边界](math_tools/CARD-wilson-two-ends-return.md) · [主控的带边框 Hankel 定理](scalar/shear_renewal_single_copy.md) · [主工具卡](math_tools/CARD-wilson-two-ends.md)

从本目录运行 sha256sum --check SHA256SUMS-return 核对补充文件，再运行 python3 -B -m scalar.shear_two_window_inertia。输入自己的矩可同时添加 --q 4/5 和 --moments，输入阶数为从零阶起的偶数个矩，使用有理数。返回第一个能严格排除该 q 的次数，空值表示所给有限矩尚不能将它排除。程序使用精确矩，带误差的原格读数须另行认证。
