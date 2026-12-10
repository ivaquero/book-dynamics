#import "@preview/qooklet:0.7.2": *
#import "@preview/touying-quick:0.5.0": *
#import "@preview/physica:0.9.8": *
#import "@preview/rexllent:0.4.1": xlsx-parser
#import "@preview/subpar:0.2.2": grid as sgrid
#import "@preview/typed-smiles:0.14.0": ce

#let info = toml("info.toml").global
#let slide = toml("info.toml").slide

#let book-styles = toml("qooklet-styles.toml")

#let bib-entries = {
  let d = (:)
  for chunk in str(read("dynam.bib", encoding: none)).split(regex("(?m)^@")) {
    if chunk.trim() == "" { continue }
    let entry = "@" + chunk
    let m = entry.match(regex("^@[a-zA-Z]+\\{([^,]+),"))
    if m != none { d.insert(m.captures.at(0), entry.trim()) }
  }
  d
}

#let chapterbib(src) = {
  let keys = ()
  // 路径解析以本文件（lib/）为基准，故前置 ../ 回到仓库根。
  for m in str(read("../" + src, encoding: none)).matches(regex("@[A-Za-z][A-Za-z0-9_:-]*")) {
    let k = m.text.slice(1)
    if k in bib-entries and not keys.contains(k) { keys.push(k) }
  }
  if keys.len() == 0 { return }
  bibliography(
    bytes(keys.map(k => bib-entries.at(k)).join("\n\n")),
    style: "future-science",
  )
}

// —— 可复用辅助：章末配套代码 ——

// 章末“配套代码”清单：一条调用列出该章所有脚本（路径相对于仓库根目录）。
#let companion(..paths) = grid(
  columns: 1,
  rows: paths.len(),
  row-gutter: 3pt,
  inset: 0pt,
  ..paths.map(p => [#raw(p, block: false)]),
)
