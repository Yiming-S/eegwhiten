# Run after pkgdown renders the Pages site. Keep the release identity in CITATION.cff.
site <- yaml::read_yaml("_pkgdown.yml")
root <- site$url
release <- yaml::read_yaml("CITATION.cff")
pkg <- read.dcf("DESCRIPTION")
author <- release$authors[[1]]
stopifnot(endsWith(root, "/"), release$title == pkg[1, "Package"],
          release$version == pkg[1, "Version"])
software <- list(
  "@context" = "https://schema.org", "@type" = "SoftwareSourceCode",
  name = release$title, description = site$home$description,
  url = root, codeRepository = release[["repository-code"]],
  programmingLanguage = "R", version = release$version,
  identifier = paste0("https://doi.org/", release$doi),
  license = paste0("https://spdx.org/licenses/", release$license, ".html"),
  author = list("@type" = "Person", "@id" = author$orcid,
                name = paste(author[["given-names"]], author[["family-names"]]))
)

# Keep the root URL consistent in the sitemap, HTML and project links.
path <- "docs/sitemap.xml"
sitemap <- xml2::read_xml(path)
locations <- function() xml2::xml_find_all(sitemap, "//*[local-name()='loc']")
loc <- locations()
urls <- xml2::xml_text(loc)
xml2::xml_remove(xml2::xml_parent(loc[urls == paste0(root, "404.html")]))
xml2::xml_set_text(loc[urls == paste0(root, "index.html")], root)
urls <- xml2::xml_text(locations())
stopifnot(root %in% urls, all(startsWith(urls, root)), !anyDuplicated(urls),
          !any(paste0(root, c("404.html", "index.html")) %in% urls))
xml2::write_xml(sitemap, path)

guides <- list.files("vignettes/articles", pattern = "[.]Rmd$")
articles <- paste0("articles/", c("eegwhiten-intro", tools::file_path_sans_ext(guides)), ".html")
required <- c("reference/index.html", "articles/index.html", articles)
stopifnot(all(paste0(root, required) %in% urls))
read_page <- function(file) {
  xml2::read_html(file, options = c("RECOVER", "NOERROR", "NOWARNING"))
}
one <- function(page, xpath) {
  x <- xml2::xml_text(xml2::xml_find_all(page, xpath))
  stopifnot(length(x) == 1L, nzchar(trimws(x)))
  x
}
descriptions <- titles <- character()
for (url in urls) {
  rel <- if (url == root) "index.html" else substring(url, nchar(root) + 1L)
  file <- file.path("docs", rel)
  page <- read_page(file)
  header <- xml2::xml_find_first(page, "//head")
  xml2::xml_remove(xml2::xml_find_all(header, "link[@rel='canonical']"))
  xml2::xml_add_child(header, "link", rel = "canonical", href = url)
  if (url == root) {
    schema <- xml2::xml_add_child(header, "script", type = "application/ld+json")
    xml2::xml_set_text(schema, jsonlite::toJSON(software, auto_unbox = TRUE, pretty = TRUE))
  }
  xml2::write_html(page, file, options = character())
  # Inspect the serialized HTML that goes into the Pages artifact.
  page <- read_page(file)
  stopifnot(one(page, "//head/link[@rel='canonical']/@href") == url)
  if (url == root) {
    one(page, "//head/meta[@name='google-site-verification']/@content")
    data <- one(page, "//head/script[@type='application/ld+json']")
    stopifnot(jsonlite::fromJSON(data)$identifier == software$identifier)
  }
  if (rel %in% articles) {
    titles <- c(titles, one(page, "//head/title"))
    descriptions <- c(descriptions, one(page, "//head/meta[@name='description']/@content"))
    links <- xml2::xml_attr(xml2::xml_find_all(page, "//a[@href]"), "href")
    local <- sub("[?#].*$", "", links)
    local <- local[grepl("^[a-zA-Z0-9_.-]+[.]html$", local)]
    stopifnot(all(file.exists(file.path("docs/articles", local))))
  }
}
stopifnot(!anyDuplicated(titles), !anyDuplicated(descriptions))
message("Verified ", length(urls), " canonical URLs and ", length(titles), " article descriptions.")
