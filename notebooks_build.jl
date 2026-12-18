cd(@__DIR__)

import Pkg

Pkg.activate(@__DIR__)
Pkg.instantiate()

import PlutoPages

const ROOT = @__DIR__
const INPUT_DIR = joinpath(ROOT, "notebooks")
const OUTPUT_DIR = joinpath(ROOT, "_site")
const CACHE_DIR = joinpath(ROOT, "_cache")

isdir(OUTPUT_DIR) && rm(OUTPUT_DIR; recursive=true, force=true)
mkpath(OUTPUT_DIR)
mkpath(CACHE_DIR)

PlutoPages.generate(;
    input_dir=INPUT_DIR,
    output_dir=OUTPUT_DIR,
    cache_dir=CACHE_DIR,
    html_report_path=joinpath(ROOT, "notebooks_generation_report.html"),
)

const COURSE_DIR = joinpath(OUTPUT_DIR, "course")
if isdir(COURSE_DIR)
    for entry in readdir(COURSE_DIR)
        target = joinpath(COURSE_DIR, entry, "index.html")
        isfile(target) || continue
        stub_dir = joinpath(OUTPUT_DIR, entry)
        isdir(stub_dir) && continue
        mkpath(stub_dir)
        open(joinpath(stub_dir, "index.html"), "w") do io
            write(
                io,
                """
      <!doctype html>
      <html lang="zh-CN">
      <head>
      <meta charset="utf-8">
      <meta http-equiv="refresh" content="0; url=../course/$entry/">
      <link rel="canonical" href="../course/$entry/">
      <title>页面已移动</title>
      </head>
      <body>
      <p>该章节已移动至 <a href="../course/$entry/">../course/$entry/</a>，请点击跳转。</p>
      </body>
      </html>
      """
            )
        end
    end
end

println("Notebook site generated in ", OUTPUT_DIR)
