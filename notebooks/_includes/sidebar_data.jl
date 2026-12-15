Dict(
    "main" => [
        "正文" => collections["course"].pages ∩ collections["track_comp"].pages,
        "附录" => collections["extras"].pages ∩ collections["track_comp"].pages,
    ],
)
