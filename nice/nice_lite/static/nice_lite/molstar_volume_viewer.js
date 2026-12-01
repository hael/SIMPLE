const DEFAULT_SURFACE_COLOR = 0x808080;
const DEFAULT_VISIBLE_VOXEL_FRACTION = 0.01;
const STARTING_ZOOM_FACTOR = 2;

function selectedVolumeOption(sourceSelect) {
    return sourceSelect.options[sourceSelect.selectedIndex] || null;
}

function datasetNumber(option, name) {
    const value = Number(option?.dataset[name]);
    return Number.isFinite(value) ? value : null;
}

function volumeDensityRange(option) {
    const minimum = datasetNumber(option, "volumeMinimum");
    const maximum = datasetNumber(option, "volumeMaximum");
    return minimum !== null && maximum !== null && maximum > minimum
        ? {minimum, maximum}
        : null;
}

function densityToInt8(option, value) {
    const range = volumeDensityRange(option);
    // Match the server's linear conversion while keeping controls in source units.
    return range
        ? Math.max(-128, Math.min(127,
            -128 + 255 * (value - range.minimum) / (range.maximum - range.minimum)))
        : value;
}

function int8ToDensity(option, value) {
    const range = volumeDensityRange(option);
    return range
        ? range.minimum + (value + 128) * (range.maximum - range.minimum) / 255
        : value;
}

function topOnePercentThreshold(values) {
    // The volume endpoint sends signed 8-bit voxels, so a histogram avoids
    // sorting or copying the full grid in the browser.
    if (!(values instanceof Int8Array) || !values.length) {
        throw new Error("The loaded volume has no 8-bit voxel data.");
    }
    const counts = new Uint32Array(256);
    for (const value of values) {
        counts[value + 128] += 1;
    }

    let remaining = Math.max(1, Math.ceil(values.length * DEFAULT_VISIBLE_VOXEL_FRACTION));
    for (let value = 127; value >= -128; value--) {
        remaining -= counts[value + 128];
        if (remaining <= 0) {
            return value;
        }
    }
}

function formatDensity(value) {
    return Number(value.toPrecision(5)).toString();
}

function configureIsovalueControl(option, input, text, value) {
    const range = volumeDensityRange(option);
    for (const control of [input, text]) {
        control.min = String(range?.minimum ?? -128);
        control.max = String(range?.maximum ?? 127);
        control.step = "any";
    }
    input.value = String(value);
    text.value = formatDensity(value);
}

async function updateMolstarIsovalue(viewer, absoluteValue) {
    const representation = viewer.plugin.managers.volume.hierarchy.current
        .volumes[0]?.representations[0]?.cell;
    const transform = representation?.transform;
    if (!transform?.params || transform.params.type?.name !== "isosurface") {
        return false;
    }

    await viewer.plugin.build().to(transform.ref).update({
        ...transform.params,
        type: {
            ...transform.params.type,
            params: {
                ...transform.params.type.params,
                isoValue: {kind: "absolute", absoluteValue},
            },
        },
    }).commit();
    return true;
}

async function addMolstarSurface(viewer, volume, absoluteValue) {
    const {registry, themes} = viewer.plugin.representation.volume;
    const isosurface = registry.get("isosurface");
    const color = themes.colorThemeRegistry.get("uniform");
    const size = themes.sizeThemeRegistry.get("uniform");
    await viewer.plugin.build().to(volume.cell).apply(
        window.molstar.lib.plugin.StateTransforms.Representation.VolumeRepresentation3D,
        {
            type: {name: "isosurface", params: {
                ...isosurface.defaultValues,
                gpuDataType: "float",
                isoValue: {kind: "absolute", absoluteValue},
            }},
            colorTheme: {name: "uniform", params: {
                ...color.defaultValues,
                value: DEFAULT_SURFACE_COLOR,
            }},
            sizeTheme: {name: "uniform", params: size.defaultValues},
        },
    ).commit();
}

function formatVolumeMetadata(option) {
    const dimensions = ["volumeWidth", "volumeHeight", "volumeDepth"]
        .map((name) => datasetNumber(option, name));
    const voxelSize = ["volumeVoxelX", "volumeVoxelY", "volumeVoxelZ"]
        .map((name) => datasetNumber(option, name));
    const details = [];
    if (dimensions.every((value) => value !== null)) {
        details.push(`${dimensions.join(" × ")} voxels`);
    }
    if (voxelSize.every((value) => value !== null)) {
        details.push(`${voxelSize.map((value) => value.toPrecision(4)).join(" × ")} Å/voxel`);
    }
    return details.join(" · ");
}

function startingCameraSnapshot(scene, camera) {
    const {center, radius} = scene.boundingSphereVisible;
    const snapshot = camera.getFocus(center, radius);
    const {position, target} = snapshot;
    if (!position || !target) {
        return snapshot;
    }
    return {
        ...snapshot,
        position: position.map((coordinate, index) => (
            target[index]
            + (coordinate - target[index]) / STARTING_ZOOM_FACTOR
        )),
    };
}

async function initializeMolstarVolumeViewer(root) {
    const sourceSelect = root.querySelector("[data-volume-source]");
    const backgroundSelect = root.querySelector("[data-volume-background]");
    const isovalueInput = root.querySelector("[data-volume-isovalue]");
    const isovalueText = root.querySelector("[data-volume-isovalue-text]");
    const resetButton = root.querySelector("[data-volume-reset]");
    const viewport = root.querySelector("[data-volume-viewport]");
    const host = root.querySelector("[data-volume-molstar]");
    const metadata = root.querySelector("[data-volume-metadata]");
    const loadingIndicator = root.querySelector("[data-volume-loading]");
    if (!window.molstar?.Viewer || [
        sourceSelect, backgroundSelect, isovalueInput, isovalueText,
        resetButton, viewport, host, metadata,
    ].some((element) => !element)) {
        return;
    }

    const viewer = await window.molstar.Viewer.create(host, {
        layoutIsExpanded: false,
        layoutShowControls: false,
        layoutShowRemoteState: false,
        layoutShowSequence: false,
        layoutShowLog: false,
        layoutShowLeftPanel: false,
        viewportShowExpand: false,
        viewportShowSelectionMode: false,
        viewportShowAnimation: false,
        viewportShowTrajectoryControls: false,
        viewportBackgroundColor: "#ffffff",
    });

    viewer.plugin.canvas3d?.setProps({
        trackball: {
            minDistance: 0.01,
            autoAdjustMinMaxDistance: {
                name: "on",
                params: {
                    minDistanceFactor: 0,
                    minDistancePadding: 0.1,
                    maxDistanceFactor: 10,
                    maxDistanceMin: 20,
                },
            },
        },
    });

    const applyBackground = () => {
        const black = backgroundSelect.value === "black";
        const color = black ? 0x000000 : 0xffffff;
        viewport.style.backgroundColor = black ? "#000000" : "#ffffff";
        viewer.plugin.canvas3d?.setProps({renderer: {backgroundColor: color}});
    };
    const resetCamera = (durationMs) => viewer.plugin.canvas3d?.requestCameraReset({
        durationMs, snapshot: startingCameraSnapshot,
    });

    let isovalueUpdateTimer = null;
    let isovalueUpdatePromise = Promise.resolve();
    let defaultDensityValue = null;
    const applyIsovalue = (value) => {
        const renderValue = densityToInt8(selectedVolumeOption(sourceSelect), value) + 128;
        isovalueUpdatePromise = isovalueUpdatePromise
            .catch(() => {})
            .then(() => updateMolstarIsovalue(viewer, renderValue));
        return isovalueUpdatePromise;
    };

    const scheduleIsovalueUpdate = (value) => {
        if (!Number.isFinite(value)) {
            return;
        }
        window.clearTimeout(isovalueUpdateTimer);
        isovalueUpdateTimer = window.setTimeout(() => {
            applyIsovalue(value).catch((error) => {
                console.error("Unable to update the Mol* iso value.", error);
            });
        }, 100);
    };

    const loadSelectedVolume = async () => {
        const option = selectedVolumeOption(sourceSelect);
        if (!option?.value) {
            return;
        }

        sourceSelect.disabled = true;
        isovalueInput.disabled = true;
        isovalueText.disabled = true;
        resetButton.disabled = true;
        metadata.textContent = formatVolumeMetadata(option);
        loadingIndicator?.classList.remove("hidden");
        window.clearTimeout(isovalueUpdateTimer);
        await isovalueUpdatePromise.catch(() => {});
        defaultDensityValue = null;
        try {
            await viewer.plugin.clear();
            await viewer.loadVolumeFromUrl(
                {url: option.value, format: "ccp4", isBinary: true},
                [],
                {entryId: option.dataset.volumeName || "solve3D"},
            );
            const volume = viewer.plugin.managers.volume.hierarchy.current.volumes[0];
            const grid = volume?.cell?.obj?.data?.grid;
            const voxels = grid?.cells?.data;
            const value = int8ToDensity(
                option, topOnePercentThreshold(voxels),
            );
            // Mol* reverses surface orientation for negative contours. Shift
            // both voxels and contours so rendering is independent of that sign.
            grid.cells = {...grid.cells, data: Uint8Array.from(voxels, (value) => value + 128)};
            grid.stats = {
                ...grid.stats,
                min: grid.stats.min + 128,
                max: grid.stats.max + 128,
                mean: grid.stats.mean + 128,
            };
            configureIsovalueControl(option, isovalueInput, isovalueText, value);
            await addMolstarSurface(viewer, volume, densityToInt8(option, value) + 128);
            applyBackground();
            resetCamera(0);
            isovalueInput.disabled = false;
            isovalueText.disabled = false;
            defaultDensityValue = value;
        } catch (error) {
            console.error("Unable to load the Batch volume in Mol*.", error);
        } finally {
            sourceSelect.disabled = false;
            resetButton.disabled = defaultDensityValue === null;
            loadingIndicator?.classList.add("hidden");
        }
    };

    backgroundSelect.addEventListener("change", applyBackground);
    isovalueInput.addEventListener("input", () => {
        const value = Number(isovalueInput.value);
        isovalueText.value = formatDensity(value);
        scheduleIsovalueUpdate(value);
    });
    isovalueText.addEventListener("input", () => {
        const value = isovalueText.valueAsNumber;
        if (!Number.isFinite(value)) {
            return;
        }
        isovalueInput.value = String(value);
        scheduleIsovalueUpdate(Number(isovalueInput.value));
    });
    resetButton.addEventListener("click", async () => {
        if (defaultDensityValue === null) {
            return;
        }
        window.clearTimeout(isovalueUpdateTimer);
        configureIsovalueControl(
            selectedVolumeOption(sourceSelect), isovalueInput, isovalueText,
            defaultDensityValue,
        );
        try {
            await applyIsovalue(defaultDensityValue);
            isovalueInput.disabled = false;
            isovalueText.disabled = false;
        } catch (error) {
            console.error("Unable to reset the Mol* iso value.", error);
        }
        resetCamera(250);
    });
    sourceSelect.addEventListener("change", loadSelectedVolume);

    const resizeObserver = typeof ResizeObserver === "undefined"
        ? null
        : new ResizeObserver(() => viewer.handleResize());
    resizeObserver?.observe(host);
    window.addEventListener("pagehide", () => {
        window.clearTimeout(isovalueUpdateTimer);
        resizeObserver?.disconnect();
        viewer.dispose();
    }, {once: true});

    applyBackground();
    await loadSelectedVolume();
}

// Download control (see _cls3D_volume_viewer.html). Downloads always fetch the
// SIMPLE job's own file named by the option's data-volume-download (or a menu
// item's href, rendered from the same path), never the compact Mol* copy behind
// the option's value, so they do not wait for Mol* to load.
const VOLUME_DOWNLOAD_ERROR_MS = 6000;
const volumeDownloadErrorTimers = new WeakMap();
let volumeDownloadFrame = null;
let pendingVolumeDownloadRoot = null;

function showVolumeDownloadError(root, visible) {
    const message = root.querySelector("[data-volume-download-error]");
    if (!message) {
        return;
    }
    window.clearTimeout(volumeDownloadErrorTimers.get(message));
    message.classList.toggle("hidden", !visible);
    if (visible) {
        volumeDownloadErrorTimers.set(message, window.setTimeout(
            () => message.classList.add("hidden"), VOLUME_DOWNLOAD_ERROR_MS,
        ));
    }
}

function volumeDownloadFrameName() {
    // One hidden frame per page receives the ZIP form posts: an attachment goes
    // to the download manager and never renders, so a document that does render
    // here is an error response, and the viewer page itself is never replaced.
    if (!volumeDownloadFrame) {
        volumeDownloadFrame = document.createElement("iframe");
        volumeDownloadFrame.name = "nice-volume-download";
        volumeDownloadFrame.hidden = true;
        volumeDownloadFrame.setAttribute("aria-hidden", "true");
        volumeDownloadFrame.addEventListener("load", () => {
            const root = pendingVolumeDownloadRoot;
            pendingVolumeDownloadRoot = null;
            if (!root) {
                return;
            }
            let frameDocument = null;
            try {
                frameDocument = volumeDownloadFrame.contentDocument;
            } catch (error) {
                frameDocument = null;
            }
            if (frameDocument?.URL === "about:blank") {
                return;
            }
            showVolumeDownloadError(root, true);
        });
        document.body.appendChild(volumeDownloadFrame);
    }
    return volumeDownloadFrame.name;
}

function initializeVolumeDownload(root) {
    const sourceSelect = root.querySelector("[data-volume-source]");
    // Not "[data-volume-download]": every option carries that attribute (its URL)
    // and comes first, so the control has a name of its own.
    const control = root.querySelector("[data-volume-download-control]");
    if (!sourceSelect || !control) {
        return;
    }
    const links = control.querySelectorAll("[data-volume-download-link]");
    const items = control.querySelectorAll("[data-volume-download-item]");
    const toggle = control.querySelector("[data-volume-download-toggle]");
    const menu = control.querySelector("[data-volume-download-menu]");
    const form = control.querySelector("[data-volume-download-all]");

    const syncLinks = () => {
        const option = selectedVolumeOption(sourceSelect);
        const url = option?.dataset.volumeDownload;
        if (!url) {
            return;
        }
        const title = `download ${option.dataset.volumeName || "the displayed volume"} (.mrc)`;
        for (const link of links) {
            link.href = url;
            link.title = title;
        }
        // The menu offers each volume type of the displayed state; each item keeps
        // its own server-rendered href, and the displayed type is marked the way the
        // toolbar marks the selected kind button.
        for (const item of items) {
            const sameState = item.dataset.volumeDownloadState === option.dataset.volumeState;
            const displayed = sameState
                && item.dataset.volumeDownloadKind === option.dataset.volumeKind;
            item.classList.toggle("hidden", !sameState);
            item.classList.toggle("font-medium", displayed);
            item.classList.toggle("bg-streamring/20", displayed);
            if (displayed) {
                item.setAttribute("aria-current", "true");
            } else {
                item.removeAttribute("aria-current");
            }
        }
    };

    const setMenuOpen = (open) => {
        if (!toggle || !menu) {
            return;
        }
        menu.classList.toggle("hidden", !open);
        toggle.setAttribute("aria-expanded", String(open));
    };

    toggle?.addEventListener("click", (event) => {
        event.stopPropagation();
        setMenuOpen(menu.classList.contains("hidden"));
    });
    for (const link of [...links, ...items]) {
        link.addEventListener("click", () => setMenuOpen(false));
    }
    if (form) {
        // Created now, not on the first click, so the frame's own blank load is long over.
        form.target = volumeDownloadFrameName();
        form.addEventListener("submit", () => {
            pendingVolumeDownloadRoot = root;
            showVolumeDownloadError(root, false);
            setMenuOpen(false);
        });
    }
    document.addEventListener("click", (event) => {
        if (!control.contains(event.target)) {
            setMenuOpen(false);
        }
    });
    document.addEventListener("keydown", (event) => {
        if (event.key === "Escape") {
            setMenuOpen(false);
        }
    });

    sourceSelect.addEventListener("change", syncLinks);
    syncLinks();
}

// Hidden stage panels should not compete with navigation for volume downloads.
const volumeViewerObserver = new IntersectionObserver((entries, observer) => {
    for (const entry of entries) {
        if (!entry.isIntersecting) continue;
        observer.unobserve(entry.target);
        initializeMolstarVolumeViewer(entry.target).catch((error) => {
            console.error("Unable to initialize the Batch Mol* viewer.", error);
        });
    }
});

for (const root of document.querySelectorAll("[data-volume-viewer]")) {
    initializeVolumeDownload(root);
    volumeViewerObserver.observe(root);
}
