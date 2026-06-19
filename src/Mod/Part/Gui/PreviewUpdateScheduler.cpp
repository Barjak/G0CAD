// SPDX-License-Identifier: LGPL-2.1-or-later
/****************************************************************************
 *                                                                          *
 *   Copyright (c) 2026 Kacper Donat <kacper@kadet.net>                     *
 *                                                                          *
 *   This file is part of FreeCAD.                                          *
 *                                                                          *
 *   FreeCAD is free software: you can redistribute it and/or modify it     *
 *   under the terms of the GNU Lesser General Public License as            *
 *   published by the Free Software Foundation, either version 2.1 of the   *
 *   License, or (at your option) any later version.                        *
 *                                                                          *
 *   FreeCAD is distributed in the hope that it will be useful, but         *
 *   WITHOUT ANY WARRANTY; without even the implied warranty of             *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU       *
 *   Lesser General Public License for more details.                        *
 *                                                                          *
 *   You should have received a copy of the GNU Lesser General Public       *
 *   License along with FreeCAD. If not, see                                *
 *   <https://www.gnu.org/licenses/>.                                       *
 *                                                                          *
 ***************************************************************************/

#include "PreviewUpdateScheduler.h"

#include <Base/Console.h>
#include <Base/Exception.h>
#include <Base/Sequencer.h>

#include <Standard_Failure.hxx>

FC_LOG_LEVEL_INIT("Part", true, true);

using namespace PartGui;

QtPreviewUpdateScheduler::QtPreviewUpdateScheduler(QObject* parent)
    : QObject(parent)
{}

void QtPreviewUpdateScheduler::schedulePreviewRecompute(App::DocumentObject* object)
{
    if (!object) {
        return;
    }

    toBeUpdated.emplace(object);

    // if method call was already scheduled there is no need to queue another one
    if (scheduled) {
        return;
    }

    scheduled = true;

    QMetaObject::invokeMethod(this, &QtPreviewUpdateScheduler::flush, Qt::QueuedConnection);
}

void QtPreviewUpdateScheduler::flush()
{
    scheduled = false;

    // Re-entrancy guard. flush() can be reached from *inside* a running operation:
    // a long OCCT boolean reports progress, Gui::SequencerBar::setProgress() pumps
    // the Qt event loop (qApp->processEvents()), and that delivers this queued
    // flush. Running updatePreview() now would launch a second OCCT boolean nested
    // inside the first; OCCT's OSD_ThreadPool is not re-entrant, so it deadlocks
    // (PartDesign Hole task dialog with many holes). Key off the progress sequencer
    // rather than Document::Recomputing: the task dialogs recompute via
    // recomputeFeature(), which does NOT set that status, but every progress-tracked
    // op runs a SequencerLauncher. If one is active we are nested -- defer the whole
    // flush and re-post it. Qt's sendPostedEvents snapshots the queue, so the re-post
    // fires on a later event-loop pass (after the op finishes), never within the
    // in-flight processEvents() -- no busy spin.
    if (Base::Sequencer().isRunning()) {
        if (!this->toBeUpdated.empty() && !scheduled) {
            scheduled = true;
            QMetaObject::invokeMethod(this, &QtPreviewUpdateScheduler::flush, Qt::QueuedConnection);
        }
        return;
    }

    // use std::exchange to prevent race conditions on updates that could occur during a flush
    for (auto objects = std::exchange(this->toBeUpdated, {}); auto& object : objects) {
        if (object.expired()) {
            continue;
        }

        if (auto* previewExtension = object->getExtensionByType<Part::PreviewExtension>(true)) {
            try {
                previewExtension->updatePreview();
            }
            catch (Standard_Failure& e) {
                FC_ERR("Preview update failed: " << e.GetMessageString());
            }
            catch (Base::Exception& e) {
                FC_ERR("Preview update failed: " << e.what());
            }
        }
    }
}

#include "moc_PreviewUpdateScheduler.cpp"
