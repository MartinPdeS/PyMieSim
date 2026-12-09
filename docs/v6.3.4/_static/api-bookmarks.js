// Old module URLs included the qualified class or member name in the fragment.
const fragment = window.location.hash.slice(1);
if (fragment.startsWith("PyMieSim.")) {
    for (const link of document.querySelectorAll("article a[href*='generated/PyMieSim.']")) {
        const destination = new URL(link.href);
        const className = destination.pathname.split("/").pop().replace(/\.html$/, "");
        if (fragment === className || fragment.startsWith(className + ".")) {
            destination.hash = fragment;
            window.location.replace(destination);
            break;
        }
    }
}
